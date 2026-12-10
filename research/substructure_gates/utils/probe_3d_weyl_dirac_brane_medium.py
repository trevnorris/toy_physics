#!/usr/bin/env python3
"""
Probe 14: Microscopic Brane-Medium Architecture — 3D Chiral p-Wave Superfluid (3He-A),
4+1D Finite-Thickness Domain-Wall Brane (Jackiw-Rebbi / Kaplan), Schwinger Induced
4:7 Birefringence vs. Spin-0 Kill, and Sakharov Induced Gravity from Exact S^4 Spectra.

Purpose
-------
Probe 13 proved that clearing the 7-14 GeV LEP self-energy wall while preserving short-
distance QED running alpha(Q) > alpha(0) requires THREE ingredients together:
  (1) a zero-drag omega^3 churning background sea;
  (2) a chiral Spin-1/2 minimal g = 2 excitation; and
  (3) a Pauli-blocked fermionic Dirac vacuum sea.

Probe 14 tests concrete microscopic condensed-matter / extra-dimensional brane media
that naturally host a filled fermionic vacuum sea, identifying both what EMERGES
automatically and every HONEST KILL or OPEN WALL that narrows down our physical model:

  P14A - 3D Non-Relativistic Chiral p-Wave Superfluid (3He-A / Volovik Weyl Medium):
         * Starts from a strictly non-relativistic 3D fermionic fluid (one BdG spin block):
             H_BdG(p) = (|p|^2/(2 m*) - mu) tau_3 + (Delta_0/p_F)(p.e_1 tau_1 + p.e_2 tau_2)
           with zero relativistic axioms, photons, or gravity input by hand.
         * Proves topologically protected 3D Berry-curvature monopoles N_3 = +1 and -1 at
           p = +-p_F l_hat (exact symbolic isotropic density, exact anisotropic integral, and
           1D axial-symmetry Gauss-Legendre surface flux on full nonlinear BdG at 1,800:1 and
           1:1 anisotropy to < 1e-13).
         * Derives the exact emergent Painleve-Gullstrand inverse light-cone metric g^{mu nu}
           for the linearized Weyl cone in node-relative energy E_rel = E_lab - v_s . p_node
           and node-relative momentum q = p - p_node (speeds c_par = p_F/m*, c_perp = Delta_0/p_F,
           flow v_s) and emergent gauge potential A_eff = p_F l_hat.
         * HONEST KILL #1 (Quasiparticle speed anisotropy): assumed liquid 3He-A quasiparticle
           speeds (55 vs 0.03 m/s) have c_par / c_perp = 1,833:1 unless tuned to Delta_0 = 2 mu
           (applying a photon Michelson-Morley bound requires a photon model sharing this cone).
         * HONEST KILL #2 (Axial vs. Vector U(1) charge): A_eff = p_F l_hat shifts the +1
           and -1 Weyl nodes in OPPOSITE directions (q_R = +1, q_L = -1 => axial charge Q_axial).
           Symbolic commutator proves [M_dirac, Q_axial] != 0 (off-diagonal +-2 I): a bare
           gauge-invariant Dirac mass is excluded for this axial charge assignment!

  P14B - The 4+1D Finite-Thickness Brane-Slab Cure (Jackiw-Rebbi 1976 / Kaplan 1992):
         * Models our 3D brane as a finite-thickness topological slab of thickness L along
           the 4th spatial dimension w: M(w) = -M_0 inside |w| < L/2, +M_0 outside |w| > L/2
           (plus smooth tanh kink-antikink walls of width M_0 a = 0.25), assuming isotropic
           tangential propagation at speed c and a shared vector U(1) charge -e ([M, Q_vector] == 0).
         * Exact symbolic + shooting ODE proof of the step-slab Dirac eigenvalue equation:
             m_eff / M_0 = exp(-L sqrt(M_0^2 - m_eff^2))  (0 < m_eff < M_0; m = M_0 nonnormalizable),
           matching direct DOP853 shooting ODE integration of (psi_L, psi_R) to < 1e-11 relative
           (observed 2.23e-12; max absolute error 7.88e-14 < 1e-12), with chiral face separation
           (<gamma^5> -> +-1 on opposite faces) and smooth tanh kink-antikink verification.
         * Inverting the step-slab relation for the input electron mass m_e = 0.5110 MeV yields
           brane thickness M_0 L = 16.79 at M_0 = 10 TeV and M_0 L = 51.53 at M_0 = M_Pl.
           The bulk continuum opens at E^2 - p_par^2 = M_0^2 (an actual leakage rate or collider
           bound requires specifying a coupling to that continuum).

  P14C - Sakharov-Schwinger Induced Electrodynamics (Exact 4:7 vs. Spin-0 7:1 Kill & E_c):
         * Exact symbolic expansion of Schwinger's (1951) 1-loop proper-time effective Lagrangian:
           - Spin-1/2 Dirac sea: s^4 coefficients c1 = -1/45, c2 = -7/45 -> weak-field
             birefringence kappa_Dirac = c2 / (4 c1) = 7/4 = 1.75 (EXACT 4:7!).
           - Spin-0 complex scalar sea (HONEST KILL of bosonic sea): c1 = +7/360, c2 = +1/90
             -> kappa_scalar = c2 / (4 c1) = 1/7 = 0.1429 (7:1, inverted by 49/4 = 12.25x!).
         * Exact high-order numerical Schwinger proper-time magnetic integral L_eff(b) from
           b = 0.01 to b = 1000 (verified against weak-field b^4/(360 pi^2) and strong-field
           logarithmic asymptote (b^2/(24 pi^2))[ln(2 b) + 12 zeta'(-1) - 1]):
           - Honest distinction vs. DBI: high-field fermion sea grows logarithmically (~ b^2 ln b),
             contrasted with the positive Born-Infeld magnetic energy magnitude sqrt(1 + b^2) - 1 (~ b).
         * Exact Schwinger electric imaginary part Im L_eff / m_e^4 = (x^2 / (8 pi^3)) Li_2(e^{-pi/x})
           (x = E / E_c, characteristic scale E_c = m_e^2 c^3/(e hbar) = 1.323e18 V/m; vacuum
           persistence decay rate uses 2 Im L_eff and is nonzero for every E > 0, rising 1.92e14x
           from E = 0.1 E_c to E = 1.0 E_c).
         * Honest order-F^2 leading-log check: 1 electron Dirac flavor cut off at M_Planck induces
           Delta(alpha^-1) = (2/(3 pi)) ln(M_Pl/m_e) = 10.93 (7.98% of 137.036); matching 137.036
           with zero bare Maxwell term and electron-equivalent log intervals needs sum Q_f^2 ~ 12.53.

  P14D - Sakharov (1967) Induced Gravity Derived Directly from Exact S^4 Heat Kernels:
         * Derives exact Seeley-DeWitt coefficients c0 and Tr(a1)/R from first principles
           by 4-point Richardson extrapolation of exact 4-sphere (S^4, R = 12/a^2) spectra
           (supplying exact c0 when extrapolating a1; verified finite to < 1e-12 absolute;
           full massless scalar determinant on compact S^4 needs a zero-mode prescription,
           leaving local coefficients unaffected):
           - Real minimal Spin-0 scalar: c0 = 1, Tr(a1)/R = +1/6 -> +Lambda^2/(192 pi^2) (G_ind > 0).
           - 4-component Spin-1/2 Dirac: c0 = 4, Tr(a1)/R = 4(1/6 - 1/4) = -1/3 (combined with
             fermion determinant sign -> +Lambda^2/(96 pi^2), positive EH coefficient G_ind > 0).
           - 2-polarization Spin-1 Maxwell (transverse 1-form minus 1 nonzero scalar ghost):
             c0 = 2, Tr(a1)/R = -2/3 -> -Lambda^2/(48 pi^2) (negative coefficient G_ind < 0!).
         * Quantitative QED background-action balance (common proper-time cutoff, zero bare EH
           term): 1 photon (-2/96) + N_D Dirac fermions (+N_D/96) gives positive 1/(16 pi G_ind)
           iff N_D > 2 (N_D = 3 matches G_N at Lambda = sqrt(6 pi) M_Pl = 4.34 M_Pl; background-action
           coefficients alone do not establish dynamical spin-2 wave stability).
         * Honest Wall (Cosmological constant & regulator dependence): QED (1 photon + 3 Dirac) has
           N_B - N_F = -10; sharp 3-momentum UV vacuum energy scales as +(N_B - N_F) Lambda^4/(16 pi^2),
           whereas the Euclidean proper-time determinant gives -(N_B - N_F) Lambda^4/(64 pi^2) before a
           vacuum counterterm (Gibbs-Duhem equilibrium cancellation is external and untested here).

Zero AST assert statements. Zero script-level RNG.
"""

from __future__ import annotations

import hashlib
import json
import math
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import sympy as sp


# =============================================================================
# Physical Constants (CODATA 2022 / SI -> Natural MeV/fm)
# =============================================================================
ALPHA = 1.0 / 137.035999177
HBARC_MEV_FM = 197.3269804
M_E_MEV = 0.51099895069
M_PLANCK_MEV = 1.220890e22                  # 1.220890e19 GeV in MeV
E_SCHWINGER_V_M = 1.32328547e18             # m_e^2 c^3 / (e hbar) in V/m
ZETA_PRIME_MINUS1 = -0.16542114370045092    # exact 1/12 - ln(Glaisher A)


def _leggauss_interval(a: float, b: float, n: int) -> tuple[np.ndarray, np.ndarray]:
    """Return Gauss-Legendre nodes and weights mapped to [a, b]."""
    u, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * u + 0.5 * (b + a), 0.5 * (b - a) * w


# =============================================================================
# MODULE P14A: 3D Chiral p-Wave Superfluid (3He-A) & Axial/Anisotropy Kills
# =============================================================================

def run_p14a() -> dict[str, Any]:
    """
    Derive emergent Weyl nodes (Berry monopoles N_3 = +-1), emergent Painleve-Gullstrand
    light-cone metric g^{mu nu}, and emergent gauge field A_eff = p_F l_hat from a strictly
    non-relativistic 3D chiral p-wave fermionic superfluid (3He-A BdG Hamiltonian), and
    prove two honest kills: ~1,800:1 speed anisotropy in raw 3He-A and axial-charge
    incompatibility ([M, Q_axial] != 0) with a gauge-invariant Dirac electron mass.
    """
    th_s, ph_s, eps_s, cpar_s, cperp_s, u_s = sp.symbols("th ph eps cpar cperp u", positive=True)
    # 1. Symbolic Berry-curvature monopole winding density for H = d(q).tau around Weyl node:
    #    d(q) = (c_perp q_x, c_perp q_y, s_node c_par q_z), s_node = +-1 at p = +-p_F z_hat.
    #    Surface density on sphere |q| = eps: (1/(4 pi)) d . (d_th d x d_ph d) / |d|^3.
    dx = cperp_s * eps_s * sp.sin(th_s) * sp.cos(ph_s)
    dy = cperp_s * eps_s * sp.sin(th_s) * sp.sin(ph_s)
    dz = cpar_s * eps_s * sp.cos(th_s)
    dvec = sp.Matrix([dx, dy, dz])
    dnorm = sp.sqrt(dx ** 2 + dy ** 2 + dz ** 2)
    cross = sp.diff(dvec, th_s).cross(sp.diff(dvec, ph_s))
    dens_plus = sp.simplify(dvec.dot(cross) / (4 * sp.pi * dnorm ** 3))
    dens_iso_exact = bool(sp.simplify(dens_plus.subs(cpar_s, cperp_s) - sp.sin(th_s) / (4 * sp.pi)) == 0)

    # Exact closed-form antiderivative for general anisotropy cpar != cperp via u = cos(th):
    #   I(u) = int du / (cperp^2 (1 - u^2) + cpar^2 u^2)^(3/2)
    #        = u / (cperp^2 sqrt(cperp^2 (1 - u^2) + cpar^2 u^2))
    #   Evaluated from -1 to +1: 2 / (cperp^2 * cpar) => N_3 = (cpar * cperp^2 / 2) * I = +1 for ALL cpar, cperp > 0!
    u_real = sp.Symbol("ur", real=True)
    denom_u = cperp_s ** 2 * (1 - u_real ** 2) + cpar_s ** 2 * u_real ** 2
    prim_u = u_real / (cperp_s ** 2 * sp.sqrt(denom_u))
    aniso_deriv_ok = bool(sp.simplify(sp.diff(prim_u, u_real) - 1 / denom_u ** sp.Rational(3, 2)) == 0)
    n3_aniso_exact = sp.simplify((cpar_s * cperp_s ** 2 / 2) * (prim_u.subs(u_real, 1) - prim_u.subs(u_real, -1)))
    aniso_chern_one = bool(n3_aniso_exact == 1)

    # Numerical 2D surface flux verification directly on full nonlinear BdG vector
    # d_BdG(p) = ((Delta_0/p_F) px, (Delta_0/p_F) py, (px^2 + py^2 + pz^2)/(2 m*) - mu)
    # around BOTH nodes p = +p_F z_hat and p = -p_F z_hat, at BOTH 1:1 and 1800:1 anisotropy!
    def _bdg_berry_flux(node_sign: int, c_par: float, c_perp: float, eps_r: float, n_u: int) -> float:
        # Set p_F = 1, m* = 1/c_par => mu = c_par / 2, Delta_0 = c_perp
        # On sphere of radius eps_r around (0, 0, node_sign):
        #   px = eps_r sin(th) cos(ph), py = eps_r sin(th) sin(ph), pz = node_sign + eps_r cos(th)
        # By exact axial symmetry around z, phi-integral = 2 pi (evaluated at ph = 0):
        #   d1 = c_perp eps_r sin(th), d2 = 0, d3 = (c_par/2)(2 node_sign eps_r cos(th) + eps_r^2)
        #   d_th d = (c_perp eps_r cos(th), 0, -c_par node_sign eps_r sin(th))
        #   d_ph d = (0, c_perp eps_r sin(th), 0)
        #   d_th d x d_ph d = (c_par c_perp node_sign eps_r^2 sin^2(th), 0, c_perp^2 eps_r^2 sin(th) cos(th))
        #   d . (d_th d x d_ph d) = c_par c_perp^2 node_sign eps_r^3 sin^3(th)
        #                           + c_perp^2 eps_r^2 sin(th) cos(th) * (c_par/2)(2 node_sign eps_r cos(th) + eps_r^2)
        # Cluster u = cos(th) right around the zero u0 = -node_sign * eps_r / 2 of d3 where |d| is smallest!
        u0 = -0.5 * node_sign * eps_r
        u_breaks = sorted([-1.0, -0.2, u0 - 2e-2, u0 - 2e-3, u0 - 2e-4, u0, u0 + 2e-4, u0 + 2e-3, u0 + 2e-2, 0.2, 1.0])
        acc = 0.0
        for a_p, b_p in zip(u_breaks[:-1], u_breaks[1:]):
            ug, wg = _leggauss_interval(a_p, b_p, n_u)
            s_sq = 1.0 - ug * ug
            d1 = c_perp * eps_r * np.sqrt(s_sq)
            d3 = 0.5 * c_par * (2.0 * node_sign * eps_r * ug + eps_r * eps_r)
            dnorm3 = (d1 * d1 + d3 * d3) ** 1.5
            # Note: sin(th) dth = du, and factor (2 pi)/(4 pi) = 1/2!
            num_over_sin = (
                c_par * (c_perp ** 2) * node_sign * (eps_r ** 3) * s_sq
                + (c_perp ** 2) * (eps_r ** 2) * ug * d3
            )
            acc += float(np.sum(wg * num_over_sin / dnorm3))
        return 0.5 * acc

    flux_records = []
    all_bdg_flux_finite = True
    max_flux_err = 0.0
    max_flux_drift = 0.0
    for label, cpar_v, cperp_v in [
        ("isotropic_unitary_1to1", 1.0, 1.0),
        ("raw_3HeA_1800to1", 1800.0, 1.0),
    ]:
        for s_node in [+1, -1]:
            f32 = _bdg_berry_flux(s_node, cpar_v, cperp_v, eps_r=1e-3, n_u=32)
            f64 = _bdg_berry_flux(s_node, cpar_v, cperp_v, eps_r=1e-3, n_u=64)
            rec_finite = bool(math.isfinite(f32) and math.isfinite(f64))
            all_bdg_flux_finite = all_bdg_flux_finite and rec_finite
            err = abs(f64 - float(s_node)) if rec_finite else float("inf")
            drift = abs(f64 - f32) if rec_finite else float("inf")
            max_flux_err = max(max_flux_err, err)
            max_flux_drift = max(max_flux_drift, drift)
            flux_records.append(
                {
                    "case": label,
                    "node_sign": s_node,
                    "anisotropy_cpar_over_cperp": cpar_v / cperp_v,
                    "values_finite": rec_finite,
                    "N3_flux": f64,
                    "abs_err_from_int": err,
                    "grid_drift": drift,
                }
            )

    # 2. Exact emergent relativistic light-cone metric g^{mu nu} check for the linearized Weyl cone:
    #    Let q = p - p_node and E_rel = E_lab - v_s . p_node (node-relative energy and momentum):
    #      E_rel = q . v_s +- sqrt(c_par^2 q_z^2 + c_perp^2 (q_x^2 + q_y^2))
    #      => (E_rel - q . v_s)^2 - c_par^2 q_z^2 - c_perp^2 (q_x^2 + q_y^2) = 0
    #    Verify exact equivalence to g^{mu nu} q_mu q_nu = 0 with q_mu = (-E_rel, q_x, q_y, q_z)!
    E_s, qx_s, qy_s, qz_s, vx_s, vy_s, vz_s = sp.symbols("E qx qy qz vx vy vz", real=True)
    # Metric inverse g^{mu nu} (Painleve-Gullstrand acoustic/superfluid metric):
    #   g^{00} = -1, g^{0i} = -v_s^i, g^{ij} = diag(c_perp^2, c_perp^2, c_par^2) - v_s^i v_s^j
    v_vec = [vx_s, vy_s, vz_s]
    c_diag = [cperp_s ** 2, cperp_s ** 2, cpar_s ** 2]
    g_inv = sp.zeros(4, 4)
    g_inv[0, 0] = -1
    for i in range(3):
        g_inv[0, i + 1] = -v_vec[i]
        g_inv[i + 1, 0] = -v_vec[i]
        for j in range(3):
            g_inv[i + 1, j + 1] = (c_diag[i] if i == j else 0) - v_vec[i] * v_vec[j]
    q_cov = sp.Matrix([-E_s, qx_s, qy_s, qz_s])
    disp_metric = sp.expand((q_cov.T * g_inv * q_cov)[0])
    disp_bdg = sp.expand(
        -((E_s - (qx_s * vx_s + qy_s * vy_s + qz_s * vz_s)) ** 2 - cperp_s ** 2 * (qx_s ** 2 + qy_s ** 2) - cpar_s ** 2 * qz_s ** 2)
    )
    metric_disp_exact = bool(sp.simplify(disp_metric - disp_bdg) == 0)
    det_g_inv = sp.simplify(g_inv.det())
    det_g_inv_exact = bool(sp.simplify(det_g_inv + cpar_s ** 2 * cperp_s ** 4) == 0)

    # 3. HONEST KILL #2 (Axial vs Vector U(1) charge in a single Weyl pair):
    #    In Weyl basis psi = (psi_R, psi_L)^T:
    #      Dirac mass matrix (in Hamiltonian H_mass = m gamma^0 = m [[0, I2], [I2, 0]]):
    #      Axial charge operator from A_eff = p_F l_hat (shifts +p_F by +A and -p_F by -A):
    #        Q_axial = diag(+I2, -I2) = gamma^5
    #      Vector electric charge operator (same charge -e on both R and L):
    #        Q_vector = diag(-I2, -I2) = -I4
    #    Verify [M_dirac, Q_axial] != 0 (gauge invariance BROKEN!) vs [M_dirac, Q_vector] == 0!
    I2 = sp.eye(2)
    Z2 = sp.zeros(2)
    M_dirac = sp.Matrix.vstack(sp.Matrix.hstack(Z2, I2), sp.Matrix.hstack(I2, Z2))
    Q_axial = sp.Matrix.vstack(sp.Matrix.hstack(I2, Z2), sp.Matrix.hstack(Z2, -I2))
    Q_vector = -sp.eye(4)
    comm_axial = sp.simplify(M_dirac * Q_axial - Q_axial * M_dirac)
    comm_vector = sp.simplify(M_dirac * Q_vector - Q_vector * M_dirac)
    axial_breaks_mass_gauge_inv = bool(comm_axial != sp.zeros(4, 4))
    vector_preserves_mass_gauge_inv = bool(comm_vector == sp.zeros(4, 4))

    # Raw 3He-A real-world speed ratio (v_F ~ 55 m/s, c_perp ~ 0.03 m/s -> ~1833:1)
    he3a_vF_m_s = 55.0
    he3a_cperp_m_s = 0.03
    he3a_anisotropy_ratio = he3a_vF_m_s / he3a_cperp_m_s

    passed = bool(
        dens_iso_exact
        and aniso_deriv_ok
        and aniso_chern_one
        and all_bdg_flux_finite
        and max_flux_err < 1e-12
        and max_flux_drift < 1e-12
        and metric_disp_exact
        and det_g_inv_exact
        and axial_breaks_mass_gauge_inv
        and vector_preserves_mass_gauge_inv
        and he3a_anisotropy_ratio > 1000.0
    )

    return {
        "module": "P14A",
        "passed": passed,
        "scope_note": (
            "Analyzes one BdG spin block of the 3D non-relativistic chiral p-wave superfluid "
            "(3He-A class) near its two Fermi-surface nodes p = +-p_F l_hat. Proves topologically "
            "protected Berry monopoles N_3 = +1 and -1 (analytically for arbitrary anisotropy and "
            "via axial-symmetry 1D Gauss-Legendre surface flux on the full nonlinear BdG dispersion "
            "at 1:1 and 1,800:1 anisotropy), exact Painleve-Gullstrand inverse metric g^{mu nu} for "
            "the linearized Weyl cone in node-relative energy E_rel = E_lab - v_s . p_node and "
            "momentum q = p - p_node, and two honest kills: (1) assumed liquid 3He-A quasiparticle "
            "speeds (55 vs 0.03 m/s) have 1,833:1 anisotropy unless tuned to Delta_0 = 2 mu (applying "
            "a photon anisotropy bound requires a photon model sharing this cone); (2) for the axial "
            "charge assignment q_R = +1, q_L = -1 from A_eff = p_F l_hat, [M_dirac, Q_axial] != 0 "
            "excludes a bare gauge-invariant Dirac mass."
        ),
        "symbolic_berry_iso_density_exact": dens_iso_exact,
        "symbolic_berry_aniso_chern_one": bool(aniso_deriv_ok and aniso_chern_one),
        "all_bdg_flux_finite": all_bdg_flux_finite,
        "max_bdg_flux_err": max_flux_err,
        "max_bdg_flux_grid_drift": max_flux_drift,
        "bdg_flux_records": flux_records,
        "symbolic_emergent_metric_exact": metric_disp_exact,
        "symbolic_det_g_inv_exact": det_g_inv_exact,
        "symbolic_axial_breaks_mass_gauge_inv": axial_breaks_mass_gauge_inv,
        "symbolic_vector_preserves_mass_gauge_inv": vector_preserves_mass_gauge_inv,
        "raw_3HeA_anisotropy_ratio": he3a_anisotropy_ratio,
    }


# =============================================================================
# MODULE P14B: 4+1D Finite-Thickness Brane-Slab Fermion (Jackiw-Rebbi / Kaplan)
# =============================================================================

def run_p14b() -> dict[str, Any]:
    """
    Solve the 4+1D -> 3+1D domain-wall fermion on a finite-thickness 3D brane slab of
    thickness L along the 4th dimension w (M(w) = -M_0 for |w| < L/2, +M_0 for |w| > L/2,
    plus smooth tanh kink-antikink walls), assuming isotropic tangential propagation and a
    shared vector electric charge -e. Proves exact step-slab tunneling mass relation
      m_eff / M_0 = exp(-L sqrt(M_0^2 - m_eff^2))  (0 < m_eff < M_0)
    verified against direct DOP853 shooting ODE integration to < 1e-11 relative (observed
    2.23e-12; max absolute error 7.88e-14 < 1e-12), chiral face separation, and step-slab
    thickness inversion for the input electron mass m_e = 0.5110 MeV.
    """
    M0_s, m_s, kap_s, e_kL_s = sp.symbols("M0 m kap e_kL", positive=True)
    # 1. Exact symbolic derivation of the step-slab brane eigenvalue equation:
    #    Coupled 1D Dirac equations along w (3D p = 0, energy = m_eff > 0):
    #      (-d_w + M(w)) psi_R = m psi_L
    #      (+d_w + M(w)) psi_L = m psi_R
    #    Outside (w > L/2, M = +M_0): decaying mode ~ exp(-kap w) with kap = sqrt(M_0^2 - m^2)
    #      => psi_R / psi_L = m / (M_0 + kap).
    #    Inside (|w| < L/2, M = -M_0), parity-even pair psi_R(w) = +psi_L(-w):
    #      psi_L(w) = kap cosh(kap w) + (M_0 + m) sinh(kap w)
    #      psi_R(w) = kap cosh(kap w) - (M_0 + m) sinh(kap w)
    #    At w = +L/2, with t = tanh(kap L / 2) = (1 - e^{-kap L}) / (1 + e^{-kap L}):
    #      psi_R / psi_L = (kap - (M_0 + m) t) / (kap + (M_0 + m) t) == m / (M_0 + kap).
    t_expr = (1 - e_kL_s) / (1 + e_kL_s)
    lhs = (kap_s - (M0_s + m_s) * t_expr) / (kap_s + (M0_s + m_s) * t_expr)
    rhs = m_s / (M0_s + kap_s)
    # Substitute M0^2 - kap^2 = m^2 by setting kap = sqrt(M0^2 - m^2) directly in solution:
    sol_raw = sp.solve(sp.simplify(lhs - rhs), e_kL_s)
    sol_sub = sp.simplify(sol_raw[0].subs(kap_s, sp.sqrt(M0_s ** 2 - m_s ** 2)))
    step_slab_exact_identity = bool(sp.simplify(sol_sub - m_s / M0_s) == 0)

    # Also verify exact Jackiw-Rebbi single-kink zero mode M(w) = M_0 tanh(w / a):
    w_s, a_s = sp.symbols("w a", real=True)
    a_pos = sp.Symbol("a_p", positive=True)
    M_kink = M0_s * sp.tanh(w_s / a_pos)
    psi_jr = sp.cosh(w_s / a_pos) ** (-M0_s * a_pos)
    jr_zero_mode_exact = bool(sp.simplify(sp.diff(psi_jr, w_s) + M_kink * psi_jr) == 0)

    # 2. Direct numerical shooting ODE verification for BOTH:
    #    (a) Exact step-slab brane (M_0 = 1 units) across L = 2, 4, 6, 8, 10;
    #    (b) Smooth physical tanh kink-antikink brane M(w) = M_0 [1 + tanh((w - L/2)/a) - tanh((w + L/2)/a)]
    #        with wall width a = 0.25 at L = 4, 6, 8!
    #    Integration uses symmetric parity IC at w = 0: psi_L(0) = 1, psi_R(0) = 1 (since psi_R(w) = +psi_L(-w)),
    #    integrating out to w_max = L/2 + W_tail and matching to decaying ratio psi_R(w_max)/psi_L(w_max) = m/(1 + sqrt(1 - m^2))!
    def _shoot_mismatch(
        m_val: float,
        L_val: float,
        smooth_a: float | None,
        w_tail: float,
        rtol: float = 1e-12,
        atol: float = 1e-14,
    ) -> tuple[float, bool, float]:
        # Integrate from w = 0 to w_max = L/2 + w_tail (for step slab, split exactly at w = L/2!)
        kap = math.sqrt(max(1e-30, 1.0 - m_val * m_val))
        target_ratio = m_val / (1.0 + kap)

        def _M_of_w(w: float) -> float:
            if smooth_a is None:
                return -1.0 if w < 0.5 * L_val else 1.0
            return 1.0 + math.tanh((w - 0.5 * L_val) / smooth_a) - math.tanh((w + 0.5 * L_val) / smooth_a)

        def _rhs(w: float, y: np.ndarray) -> list[float]:
            mw = _M_of_w(w)
            # (+d_w + M) psi_L = m psi_R  =>  d_w psi_L = -M psi_L + m psi_R
            # (-d_w + M) psi_R = m psi_L  =>  d_w psi_R = +M psi_R - m psi_L
            # Track exact norm integrals int_0^w psi_L^2 dw and int_0^w psi_R^2 dw inside DOP853
            return [-mw * y[0] + m_val * y[1], mw * y[1] - m_val * y[0], y[0] * y[0], y[1] * y[1]]

        if smooth_a is None:
            # Integrate cleanly inside [0, L/2] only (exact exterior ratio applies right at w = L/2!)
            sol = solve_ivp(_rhs, (0.0, 0.5 * L_val), [1.0, 1.0, 0.0, 0.0], method="DOP853", rtol=rtol, atol=atol)
            if not sol.success:
                return float("nan"), False, float("nan")
            pL_end, pR_end = float(sol.y[0, -1]), float(sol.y[1, -1])
            # Include exact exterior tail integral exp(-2 kap (w - L/2)) / (2 kap):
            int_L = float(sol.y[2, -1]) + (pL_end ** 2) / (2.0 * kap)
            int_R = float(sol.y[3, -1]) + (pR_end ** 2) / (2.0 * kap)
            # In Weyl basis, gamma^5 = diag(+1 on R, -1 on L) => <gamma^5>_{w>0} = (int_R - int_L)/(int_R + int_L)
            chiral_pol_pos_half = (int_R - int_L) / (int_R + int_L)
            mismatch = (pR_end - target_ratio * pL_end) / math.hypot(pL_end, pR_end)
            return mismatch, True, chiral_pol_pos_half

        w_end = 0.5 * L_val + w_tail
        sol = solve_ivp(_rhs, (0.0, w_end), [1.0, 1.0, 0.0, 0.0], method="DOP853", rtol=rtol, atol=atol)
        if not sol.success:
            return float("nan"), False, float("nan")
        pL_end, pR_end = float(sol.y[0, -1]), float(sol.y[1, -1])
        int_L = float(sol.y[2, -1]) + (pL_end ** 2) / (2.0 * kap)
        int_R = float(sol.y[3, -1]) + (pR_end ** 2) / (2.0 * kap)
        chiral_pol_pos_half = (int_R - int_L) / (int_R + int_L)
        mismatch = (pR_end - target_ratio * pL_end) / math.hypot(pL_end, pR_end)
        return mismatch, True, chiral_pol_pos_half

    all_ode_and_root_ok = True
    ode_eval_count = 0
    ode_failed_count = 0

    def _solve_slab_mode(L_val: float, smooth_a: float | None, w_tail: float = 4.0) -> tuple[float, float]:
        nonlocal ode_eval_count, ode_failed_count, all_ode_and_root_ok
        m_guess = math.exp(-L_val)
        lo = max(1e-12, 0.1 * m_guess)
        hi = min(0.999, 5.0 * m_guess)

        def _f(mv: float) -> float:
            nonlocal ode_eval_count, ode_failed_count
            val, ok, _ = _shoot_mismatch(mv, L_val, smooth_a, w_tail)
            ode_eval_count += 1
            if not ok or not math.isfinite(val):
                ode_failed_count += 1
                return float("nan")
            return val

        root, rres = brentq(_f, lo, hi, xtol=1e-18, rtol=1e-14, full_output=True)
        all_ode_and_root_ok = all_ode_and_root_ok and bool(rres.converged)
        res_end, ok_end, ch_pol = _shoot_mismatch(float(root), L_val, smooth_a, w_tail)
        ode_eval_count += 1
        if (not ok_end) or (not math.isfinite(res_end)) or (abs(res_end) > 1e-10) or (not math.isfinite(ch_pol)):
            ode_failed_count += 1
        return float(root), float(ch_pol)

    step_slab_records = []
    max_step_ode_err = 0.0
    max_step_ode_abs_err = 0.0
    for L_val in [2.0, 4.0, 6.0, 8.0, 10.0]:
        # Exact transcendental root of m = exp(-L sqrt(1 - m^2))
        m_trans, tres = brentq(
            lambda mv: mv - math.exp(-L_val * math.sqrt(1.0 - mv * mv)),
            1e-12,
            0.999999,
            xtol=1e-15,
            rtol=1e-14,
            full_output=True,
        )
        all_ode_and_root_ok = all_ode_and_root_ok and bool(tres.converged)
        m_ode, ch_pol = _solve_slab_mode(L_val, smooth_a=None)
        abs_err = abs(m_ode - float(m_trans))
        rel_err = abs_err / float(m_trans)
        max_step_ode_abs_err = max(max_step_ode_abs_err, abs_err)
        max_step_ode_err = max(max_step_ode_err, rel_err)
        step_slab_records.append(
            {
                "M0_L": L_val,
                "m_eff_exact_trans": float(m_trans),
                "m_eff_ode_shooting": m_ode,
                "abs_err": abs_err,
                "rel_err": rel_err,
                "exp_minus_M0L": math.exp(-L_val),
                "ratio_to_exp": float(m_trans) / math.exp(-L_val),
                "chiral_pol_w_gt_0": ch_pol,
            }
        )

    smooth_slab_records = []
    max_smooth_tail_drift = 0.0
    for L_val in [4.0, 6.0, 8.0]:
        m_t4, ch_pol = _solve_slab_mode(L_val, smooth_a=0.25, w_tail=4.0)
        m_t6, _ = _solve_slab_mode(L_val, smooth_a=0.25, w_tail=6.0)
        tail_drift = abs(m_t6 - m_t4) / m_t6
        max_smooth_tail_drift = max(max_smooth_tail_drift, tail_drift)
        smooth_slab_records.append(
            {
                "M0_L": L_val,
                "wall_width_M0_a": 0.25,
                "m_eff_smooth_w4": m_t4,
                "m_eff_smooth_w6": m_t6,
                "w_tail_rel_drift": tail_drift,
                "chiral_pol_w_gt_0": ch_pol,
            }
        )
    # Check exponential suppression slope of smooth wall between L = 4 and L = 8:
    # -ln(m(8)/m(4)) / 4 should be ~ 1.0 (exact M_0 decay exponent!)
    smooth_exp_slope = -math.log(smooth_slab_records[2]["m_eff_smooth_w6"] / smooth_slab_records[0]["m_eff_smooth_w6"]) / 4.0

    # 3. Physical electron mass hierarchy (m_e = 0.5110 MeV) for M_0 = 10 TeV vs M_Planck:
    #    From m_e / M_0 = exp(-M_0 L sqrt(1 - (m_e/M_0)^2)) => M_0 L = -ln(m_e / M_0) / sqrt(1 - (m_e/M_0)^2)
    hierarchy_records = []
    for label, M0_mev in [("TeV_scale_10_TeV", 1.0e7), ("Planck_scale", M_PLANCK_MEV)]:
        ratio = M_E_MEV / M0_mev
        m0_L_req = -math.log(ratio) / math.sqrt(1.0 - ratio * ratio)
        hierarchy_records.append(
            {
                "bulk_gap_scale": label,
                "M0_MeV": M0_mev,
                "M0_L_required_for_me": m0_L_req,
                "brane_thickness_fm": m0_L_req * (HBARC_MEV_FM / M0_mev),
            }
        )

    all_solvers_ok = bool(all_ode_and_root_ok and ode_eval_count > 0 and ode_failed_count == 0)

    passed = bool(
        step_slab_exact_identity
        and jr_zero_mode_exact
        and all_solvers_ok
        and max_step_ode_err < 1e-11
        and max_step_ode_abs_err < 1e-12
        and max_smooth_tail_drift < 1e-7
        and abs(smooth_exp_slope - 1.0) < 0.02
        and step_slab_records[-1]["chiral_pol_w_gt_0"] < -0.999
        and 16.0 < hierarchy_records[0]["M0_L_required_for_me"] < 17.5
        and 51.0 < hierarchy_records[1]["M0_L_required_for_me"] < 52.0
    )

    return {
        "module": "P14B",
        "passed": passed,
        "scope_note": (
            "Solves the 4+1D -> 3+1D domain-wall fermion on a finite-thickness 3D brane slab of "
            "thickness L along the 4th spatial dimension w (step-slab M(w) = +-M_0 and smooth tanh "
            "kink-antikink walls of width M_0 a = 0.25), assuming isotropic tangential propagation at "
            "speed c and a shared vector charge -e. Proves exact step-slab tunneling equation "
            "m_eff / M_0 = exp(-L sqrt(M_0^2 - m_eff^2)) (0 < m_eff < M_0; m = M_0 nonnormalizable) "
            "matched to DOP853 shooting ODE integration (< 1e-11 relative, < 1e-12 absolute), chiral "
            "face separation (<gamma^5>_{w>0} -> -1, <gamma^5>_{w<0} -> +1), and step-slab inversion "
            "for the input electron mass m_e = 0.5110 MeV (M_0 L = 16.79 at M_0 = 10 TeV; 51.53 at "
            "M_0 = M_Planck). The bulk continuum opens at E^2 - p_par^2 = M_0^2 in natural units "
            "(an actual leakage rate or collider bound requires specifying a coupling to that continuum)."
        ),
        "symbolic_step_slab_exact": step_slab_exact_identity,
        "symbolic_jackiw_rebbi_zero_mode_exact": jr_zero_mode_exact,
        "all_ode_and_root_solvers_ok": all_solvers_ok,
        "ode_eval_count": ode_eval_count,
        "ode_failed_count": ode_failed_count,
        "max_step_slab_ode_abs_err": max_step_ode_abs_err,
        "max_step_slab_ode_rel_err": max_step_ode_err,
        "max_smooth_slab_tail_drift": max_smooth_tail_drift,
        "smooth_slab_exp_decay_slope": smooth_exp_slope,
        "step_slab_records": step_slab_records,
        "smooth_slab_records": smooth_slab_records,
        "electron_hierarchy_records": hierarchy_records,
    }


# =============================================================================
# MODULE P14C: Sakharov-Schwinger Induced 4:7 Birefringence vs. Spin-0 7:1 Kill
# =============================================================================

def run_p14c() -> dict[str, Any]:
    """
    Derive from Schwinger's (1951) exact 1-loop proper-time effective action (constant fields):
      (1) Weak-field order-F^4 birefringence ratio: Spin-1/2 Dirac sea yields EXACT 4:7
          (kappa = 7/4 = 1.75), whereas a Spin-0 complex scalar sea yields 7:1
          (kappa = 1/7 = 0.1429, inverted by 49/4 = 12.25x).
      (2) High-order numerical Schwinger magnetic effective Lagrangian L_eff(b) (b = 0.01 to 1000),
          contrasting logarithmic high-field growth (b^2/(24 pi^2))[ln(2 b) + 12 zeta'(-1) - 1]
          against the positive Born-Infeld magnetic energy magnitude sqrt(1 + b^2) - 1 (~ b).
      (3) Schwinger electric imaginary part Im L_eff / m_e^4 = (x^2/(8 pi^3)) Li_2(e^{-pi/x})
          at characteristic scale E_c = 1.323e18 V/m (vacuum persistence uses 2 Im L_eff, nonzero for all E > 0).
      (4) Order-F^2 leading-log induced Maxwell check (1 electron flavor at M_Planck gives
          Delta(alpha^-1) = 10.93 = 7.98% of 137.036; effective sum Q_f^2 = 12.53 assumes
          electron-equivalent log intervals and zero bare kinetic term).
    """
    s_s, a_s, b_s = sp.symbols("s a b", positive=True)
    c1_s, c2_s = sp.symbols("c1 c2", real=True)

    # 1. Exact symbolic Schwinger proper-time series to O(s^4):
    #    a^2 - b^2 = B^2 - E^2, a*b = E.B
    #    Dirac:  K_half(s) = (s a) coth(s a) * (s b) cot(s b)
    #    Scalar: K_zero(s) = (s a / sinh(s a)) * (s b / sin(s b))
    k_dirac = sp.series(s_s * a_s * sp.coth(s_s * a_s) * s_s * b_s * sp.cot(s_s * b_s), s_s, 0, 6).removeO()
    k_dirac_s2 = sp.expand(sp.Poly(k_dirac, s_s).coeff_monomial(s_s ** 2))
    k_dirac_s4 = sp.expand(sp.Poly(k_dirac, s_s).coeff_monomial(s_s ** 4))
    sol_d = sp.solve(sp.Poly(k_dirac_s4 - (c1_s * (a_s ** 2 - b_s ** 2) ** 2 + c2_s * (a_s * b_s) ** 2), a_s, b_s).coeffs(), [c1_s, c2_s])
    dirac_c1 = sp.Rational(sol_d[c1_s])
    dirac_c2 = sp.Rational(sol_d[c2_s])
    # In L_4 = c_F [(E^2 - B^2)^2 + kappa (2 E.B)^2] = c_F [(E^2 - B^2)^2 + 4 kappa (E.B)^2], kappa = c2 / (4 c1)
    kappa_dirac = sp.Rational(dirac_c2, 4 * dirac_c1)

    k_scal = sp.series((s_s * a_s / sp.sinh(s_s * a_s)) * (s_s * b_s / sp.sin(s_s * b_s)), s_s, 0, 6).removeO()
    k_scal_s2 = sp.expand(sp.Poly(k_scal, s_s).coeff_monomial(s_s ** 2))
    k_scal_s4 = sp.expand(sp.Poly(k_scal, s_s).coeff_monomial(s_s ** 4))
    sol_s = sp.solve(sp.Poly(k_scal_s4 - (c1_s * (a_s ** 2 - b_s ** 2) ** 2 + c2_s * (a_s * b_s) ** 2), a_s, b_s).coeffs(), [c1_s, c2_s])
    scal_c1 = sp.Rational(sol_s[c1_s])
    scal_c2 = sp.Rational(sol_s[c2_s])
    kappa_scal = sp.Rational(scal_c2, 4 * scal_c1)

    dirac_s2_ok = bool(sp.simplify(k_dirac_s2 - (a_s ** 2 - b_s ** 2) / 3) == 0)
    scal_s2_ok = bool(sp.simplify(k_scal_s2 + (a_s ** 2 - b_s ** 2) / 6) == 0)
    dirac_kappa_74_exact = bool(dirac_c1 == sp.Rational(-1, 45) and dirac_c2 == sp.Rational(-7, 45) and kappa_dirac == sp.Rational(7, 4))
    scal_kappa_17_exact = bool(scal_c1 == sp.Rational(7, 360) and scal_c2 == sp.Rational(1, 90) and kappa_scal == sp.Rational(1, 7))
    kappa_inversion_ratio = float(kappa_dirac / kappa_scal)  # exact 49/4 = 12.25

    # 2. Exact numerical Schwinger proper-time magnetic integral L_eff(b) in Schwinger units (e=1, m=1, b=B/B_c):
    #    L_eff(b) = -(b^2 / (8 pi^2)) int_0^oo (dt/t^3) exp(-t/b) [t coth(t) - 1 - t^2/3]
    def _schwinger_L_mag(b_val: float, n_per_panel: int) -> float:
        breaks = [0.0, 1e-3, 0.05, 0.5, 2.0, 8.0, 30.0]
        t_max = max(45.0, 45.0 * b_val)
        while breaks[-1] < t_max:
            breaks.append(min(t_max, breaks[-1] * 2.5))
        tot = 0.0
        for a_p, b_p in zip(breaks[:-1], breaks[1:]):
            tg, wg = _leggauss_interval(a_p, b_p, n_per_panel)
            ker = np.where(
                tg < 0.05,
                -(tg ** 4) / 45.0 + 2.0 * (tg ** 6) / 945.0 - (tg ** 8) / 4725.0 + 2.0 * (tg ** 10) / 93555.0,
                tg / np.tanh(tg) - 1.0 - (tg ** 2) / 3.0,
            )
            tot += float(np.sum(wg * np.exp(-tg / b_val) * ker / (tg ** 3)))
        return -(b_val ** 2 / (8.0 * math.pi ** 2)) * tot

    mag_records = []
    all_mag_finite = True
    max_mag_drift = 0.0
    strong_const = 12.0 * ZETA_PRIME_MINUS1 - 1.0  # -2.9850537244...
    for b_val in [0.01, 1.0, 100.0, 1000.0]:
        v32 = _schwinger_L_mag(b_val, 48)
        v64 = _schwinger_L_mag(b_val, 96)
        rec_finite = bool(math.isfinite(v32) and math.isfinite(v64) and v64 != 0.0)
        all_mag_finite = all_mag_finite and rec_finite
        drift = abs(v64 - v32) / abs(v64) if rec_finite else float("inf")
        max_mag_drift = max(max_mag_drift, drift)
        weak_f4 = (b_val ** 4) / (360.0 * math.pi ** 2)
        strong_asymp = (b_val ** 2 / (24.0 * math.pi ** 2)) * (math.log(2.0 * b_val) + strong_const)
        dbi_mag_ref = math.sqrt(1.0 + b_val ** 2) - 1.0
        mag_records.append(
            {
                "b_over_Bc": b_val,
                "values_finite": rec_finite,
                "L_eff_schwinger": v64,
                "weak_F4_pred": weak_f4,
                "strong_log_asymp": strong_asymp,
                "dbi_sqrt_ref": dbi_mag_ref,
                "grid_rel_drift": drift,
            }
        )
    weak_rel_err_001 = (
        abs(mag_records[0]["L_eff_schwinger"] - mag_records[0]["weak_F4_pred"]) / mag_records[0]["weak_F4_pred"]
        if mag_records[0]["values_finite"]
        else float("inf")
    )
    strong_rel_err_1000 = (
        abs(mag_records[3]["L_eff_schwinger"] - mag_records[3]["strong_log_asymp"]) / abs(mag_records[3]["L_eff_schwinger"])
        if mag_records[3]["values_finite"]
        else float("inf")
    )

    # 3. Exact Schwinger electric imaginary part Im L_eff / m_e^4 = (x^2/(8 pi^3)) sum_{n=1}^oo exp(-n pi / x)/n^2
    #    (x = E / E_c; vacuum persistence probability decay rate per unit 4-volume uses 2 Im L_eff)
    breakdown_records = []
    for e_val in [0.01, 0.1, 0.5, 1.0, 2.0]:
        # Sum 50 terms (converged to float64 precision for all e_val <= 2.0)
        rate = sum((e_val ** 2 / (8.0 * math.pi ** 3)) * math.exp(-n * math.pi / e_val) / (n * n) for n in range(1, 51))
        breakdown_records.append(
            {
                "E_over_Ec": e_val,
                "Im_L_eff_dimless": rate,
                "log10_rate": math.log10(rate) if rate > 0.0 else float("-inf"),
            }
        )
    breakdown_turnon_ratio = breakdown_records[3]["Im_L_eff_dimless"] / breakdown_records[1]["Im_L_eff_dimless"]

    # 4. Honest order-F^2 leading-log induced Maxwell kinetic check (Landau pole / Planck-scale fraction):
    #    L_ind^(2) = -(1/(8 pi^2)) * (+(1/3)(B^2 - E^2)) * int_{1/L^2}^{1/m^2} ds/s
    #              = +(1/(24 pi^2)) (E^2 - B^2) ln(L^2/m^2) = (1/(2 e_ind^2))(E^2 - B^2)
    #    => 1/e_ind^2 = (1/(12 pi^2)) ln(L^2/m^2) => Delta(alpha^-1) = 4 pi / e_ind^2 = (2/(3 pi)) ln(L/m)!
    delta_alpha_inv_1e_planck = (2.0 / (3.0 * math.pi)) * math.log(M_PLANCK_MEV / M_E_MEV)
    alpha_inv_obs = 1.0 / ALPHA
    frac_alpha_inv_1e = delta_alpha_inv_1e_planck / alpha_inv_obs
    sum_Qf2_needed_at_planck = alpha_inv_obs / delta_alpha_inv_1e_planck

    passed = bool(
        dirac_s2_ok
        and scal_s2_ok
        and dirac_kappa_74_exact
        and scal_kappa_17_exact
        and abs(kappa_inversion_ratio - 12.25) < 1e-14
        and all_mag_finite
        and max_mag_drift < 1e-12
        and weak_rel_err_001 < 1e-4
        and strong_rel_err_1000 < 0.01
        and breakdown_records[0]["Im_L_eff_dimless"] < 1e-135
        and breakdown_turnon_ratio > 1e14
        and 10.5 < delta_alpha_inv_1e_planck < 11.5
    )

    return {
        "module": "P14C",
        "passed": passed,
        "scope_note": (
            "Derives electromagnetic vacuum nonlinearities from Schwinger's (1951) exact 1-loop "
            "proper-time effective action (constant background fields). Proves a Spin-1/2 Dirac sea "
            "yields weak-field 4:7 birefringence (kappa = 7/4 = 1.75), while a Spin-0 complex scalar "
            "sea yields 7:1 (kappa = 1/7, inverted by 49/4 = 12.25x). Exact magnetic quadrature "
            "verifies both weak-field F^4 and strong-field logarithmic growth (b^2/(24 pi^2))[ln(2 b) + "
            "12 zeta'(-1) - 1] (contrasted with the positive Born-Infeld magnetic energy magnitude "
            "sqrt(1 + b^2) - 1 including its quadratic term). Electric imaginary part Im L_eff / m_e^4 "
            "is nonzero for all E > 0 (vacuum persistence uses 2 Im L_eff) and turns on sharply around "
            "characteristic field scale E_c = 1.323e18 V/m. Order-F^2 leading-log check shows 1 electron "
            "flavor cut off at M_Planck induces Delta(alpha^-1) = 10.93 (7.98% of 137.036); sum Q_f^2 "
            "~ 12.53 assumes electron-equivalent log intervals and zero bare Maxwell kinetic term."
        ),
        "symbolic_dirac_s2_and_4to7_exact": bool(dirac_s2_ok and dirac_kappa_74_exact),
        "symbolic_scalar_s2_and_7to1_exact": bool(scal_s2_ok and scal_kappa_17_exact),
        "dirac_kappa_num": 7,
        "dirac_kappa_den": 4,
        "scalar_kappa_num": 1,
        "scalar_kappa_den": 7,
        "kappa_dirac_over_scalar_ratio": kappa_inversion_ratio,
        "all_mag_values_finite": all_mag_finite,
        "mag_max_grid_rel_drift": max_mag_drift,
        "mag_weak_001_rel_err": weak_rel_err_001,
        "mag_strong_1000_rel_err": strong_rel_err_1000,
        "schwinger_magnetic_records": mag_records,
        "E_schwinger_V_m": E_SCHWINGER_V_M,
        "schwinger_breakdown_records": breakdown_records,
        "breakdown_E1_over_E01_ratio": breakdown_turnon_ratio,
        "induced_delta_alpha_inv_1e_at_planck": delta_alpha_inv_1e_planck,
        "induced_frac_of_137_1e_at_planck": frac_alpha_inv_1e,
        "effective_sum_Qf2_needed_at_planck": sum_Qf2_needed_at_planck,
    }


# =============================================================================
# MODULE P14D: Sakharov (1967) Induced Gravity from Exact S^4 Heat Kernels
# =============================================================================

def run_p14d() -> dict[str, Any]:
    """
    Derive Sakharov's (1967) induced Einstein-Hilbert coefficient 1/(16 pi G_ind) and
    vacuum-energy regulator scaling directly from exact 4-sphere (S^4, a = 1, R = 12,
    Vol = 8 pi^2/3) heat-kernel spectra via 4-point Richardson extrapolation (supplying
    exact c0 when extrapolating a1; a full massless scalar determinant on compact S^4 needs
    a zero-mode prescription, leaving local Seeley-DeWitt coefficients unaffected):
      - Real minimal Spin-0 scalar: c0 = 1, Tr(a1)/R = +1/6 -> +1/(192 pi^2) Lambda^2 (G_ind > 0)
      - 4-component Spin-1/2 Dirac: c0 = 4, Tr(a1)/R = -1/3 -> +1/(96 pi^2) Lambda^2 (G_ind > 0)
      - 2-pol Spin-1 Maxwell (1T - 1 nonzero scalar ghost): c0 = 2, Tr(a1)/R = -2/3 -> -1/(48 pi^2) Lambda^2 (G_ind < 0)
    Under a common proper-time cutoff and zero bare Einstein term, 1 photon + N_D Dirac fermions
    yields positive 1/(16 pi G_ind) iff N_D > 2 (N_D = 3 matches G_N at Lambda = sqrt(6 pi) M_Pl;
    background-action coefficients alone do not establish dynamical spin-2 wave stability).
    """
    vol_S4 = 8.0 * math.pi ** 2 / 3.0
    R_S4 = 12.0

    # Exact S^4 (a = 1) heat kernels:
    #   Scalar (-nabla^2): l >= 0, d_l = (2 l + 3)(l + 2)(l + 1)/6, lam_l = l (l + 3)
    #   Dirac (D^2 = -nabla^2 + R/4): n >= 0, d_n = (4/3)(n + 1)(n + 2)(n + 3), lam_n = (n + 2)^2
    #   Maxwell physical 2-pol in Feynman gauge: transverse Hodge 1-form Delta_1^(T) = -nabla^2 + Ric
    #     (l >= 1, d_l = l (l + 3)(2 l + 3)/2, lam_l = (l + 1)(l + 2)) MINUS one non-zero scalar ghost
    #     (longitudinal 1-form cancels the second of the two Faddeev-Popov ghosts!).
    def _K_scalar(s_val: float, n_max: int) -> float:
        l = np.arange(0, n_max, dtype=float)
        terms = ((2.0 * l + 3.0) * (l + 2.0) * (l + 1.0) / 6.0) * np.exp(-s_val * l * (l + 3.0))
        return float(math.fsum(terms))

    def _K_dirac(s_val: float, n_max: int) -> float:
        n = np.arange(0, n_max, dtype=float)
        terms = ((4.0 / 3.0) * (n + 1.0) * (n + 2.0) * (n + 3.0)) * np.exp(-s_val * (n + 2.0) ** 2)
        return float(math.fsum(terms))

    def _K_maxwell(s_val: float, n_max: int) -> float:
        l = np.arange(1, n_max, dtype=float)
        t_1t = (l * (l + 3.0) * (2.0 * l + 3.0) / 2.0) * np.exp(-s_val * (l + 1.0) * (l + 2.0))
        t_gh = ((2.0 * l + 3.0) * (l + 2.0) * (l + 1.0) / 6.0) * np.exp(-s_val * l * (l + 3.0))
        return float(math.fsum(t_1t - t_gh))

    # 4-point Richardson extrapolation in s -> 0 for BOTH c0 and Tr(a1)/R, checked at n_max = 1500 vs 2500!
    ss = np.array([2e-3, 1e-3, 5e-4, 2.5e-4])
    V_mat = np.vander(ss, increasing=True)

    # In Euclidean effective action W_E = int d^4x_E sqrt(g) [rho_vac - R/(16 pi G_ind)]:
    #   Boson (real dof):   W_E = -(1/2) int_{1/L^2}^oo (ds/s) K(s) => coeff of -R/(16 pi G_ind) is +(1/(32 pi^2)) * (Tr(a1)/R) * L^2
    #   Fermion (Dirac):    W_E = +(1/2) int_{1/L^2}^oo (ds/s) K(s) => coeff of -R/(16 pi G_ind) is -(1/(32 pi^2)) * (Tr(a1)/R) * L^2
    # Wait verify sign carefully:
    #   Boson:   W_E|_R = -(1/2) * (1/(16 pi^2)) * (Tr(a1)/R) * R * L^2 = -(Tr(a1)/R)/(32 pi^2) L^2 R
    #            Comparing to -R/(16 pi G_ind) => 1/(16 pi G_ind) = +(Tr(a1)/R) / (32 pi^2) * L^2!
    #            Scalar (+1/6)  => +1/(192 pi^2) L^2  (positive EH coeff, G_ind > 0)
    #            Maxwell (-2/3) => -1/(48 pi^2)  L^2  (negative EH coeff, G_ind < 0)
    #   Fermion: W_E|_R = +(1/2) * (1/(16 pi^2)) * (Tr(a1)/R) * R * L^2 = +(Tr(a1)/R)/(32 pi^2) L^2 R
    #            Comparing to -R/(16 pi G_ind) => 1/(16 pi G_ind) = -(Tr(a1)/R) / (32 pi^2) * L^2!
    #            Dirac (-1/3)   => +1/(96 pi^2)  L^2  (positive EH coeff, G_ind > 0)
    species_specs = [
        ("real_minimal_scalar_spin0", _K_scalar, 1, +1, sp.Rational(1, 6), sp.Rational(1, 192)),
        ("dirac_fermion_spin_half", _K_dirac, 4, -1, sp.Rational(-1, 3), sp.Rational(1, 96)),
        ("maxwell_photon_spin1", _K_maxwell, 2, +1, sp.Rational(-2, 3), sp.Rational(-1, 48)),
    ]

    s4_records = []
    all_s4_finite = True
    max_c0_err = 0.0
    max_a1_err = 0.0
    max_nmax_drift = 0.0
    for name, k_fn, c0_int, stat_sign, a1_exact_rat, ginv_coeff_rat in species_specs:
        # stat_sign = +1 for boson, -1 for fermion
        y_c0_1000 = np.array([k_fn(sv, 1500) * (4.0 * math.pi * sv) ** 2 / vol_S4 for sv in ss])
        y_c0_2000 = np.array([k_fn(sv, 2500) * (4.0 * math.pi * sv) ** 2 / vol_S4 for sv in ss])
        c0_1000 = float(np.linalg.solve(V_mat, y_c0_1000)[0])
        c0_2000 = float(np.linalg.solve(V_mat, y_c0_2000)[0])

        y_a1_1000 = (y_c0_1000 - float(c0_int)) / (ss * R_S4)
        y_a1_2000 = (y_c0_2000 - float(c0_int)) / (ss * R_S4)
        a1_1000 = float(np.linalg.solve(V_mat, y_a1_1000)[0])
        a1_2000 = float(np.linalg.solve(V_mat, y_a1_2000)[0])

        # Induced 1/(16 pi G_ind) coefficient in units of Lambda^2 / pi^2: stat_sign * a1 / 32
        ginv_num_coeff = stat_sign * a1_2000 / 32.0
        rec_finite = all(
            math.isfinite(val) for val in (c0_1000, c0_2000, a1_1000, a1_2000, ginv_num_coeff)
        )
        all_s4_finite = all_s4_finite and rec_finite

        c0_err = abs(c0_2000 - float(c0_int)) if rec_finite else float("inf")
        a1_err = abs(a1_2000 - float(a1_exact_rat)) if rec_finite else float("inf")
        n_drift = max(abs(c0_2000 - c0_1000), abs(a1_2000 - a1_1000)) if rec_finite else float("inf")
        max_c0_err = max(max_c0_err, c0_err)
        max_a1_err = max(max_a1_err, a1_err)
        max_nmax_drift = max(max_nmax_drift, n_drift)

        ginv_num_err = abs(ginv_num_coeff - float(ginv_coeff_rat)) if rec_finite else float("inf")
        ginv_exact_ok = bool(
            rec_finite
            and sp.Rational(stat_sign) * a1_exact_rat / 32 == ginv_coeff_rat
            and ginv_num_err < 1e-12
        )
        s4_records.append(
            {
                "species": name,
                "statistics": "boson" if stat_sign == 1 else "fermion",
                "values_finite": rec_finite,
                "c0_exact": c0_int,
                "c0_richardson": c0_2000,
                "c0_abs_err": c0_err,
                "a1_exact_num": int(a1_exact_rat.p),
                "a1_exact_den": int(a1_exact_rat.q),
                "a1_richardson": a1_2000,
                "a1_abs_err": a1_err,
                "nmax_1500_vs_2500_drift": n_drift,
                "G_inv_16pi_coeff_num": int(ginv_coeff_rat.p),
                "G_inv_16pi_coeff_den": int(ginv_coeff_rat.q),
                "G_inv_16pi_coeff_float": ginv_num_coeff,
                "G_inv_16pi_num_err": ginv_num_err,
                "induces_positive_EH_coeff": bool(rec_finite and ginv_num_coeff > 0.0),
                "induces_negative_EH_coeff": bool(rec_finite and ginv_num_coeff < 0.0),
                "symbolic_and_numeric_ginv_coeff_match": ginv_exact_ok,
            }
        )

    # Quantitative QED gravity-balance theorem:
    # 1 Maxwell photon (-1/48 = -2/96) + N_D Dirac fermions (+N_D/96):
    #   Net coefficient = (N_D - 2) / (96 pi^2) * Lambda^2 = 1 / (16 pi G_ind)
    #   => Positive 1/(16 pi G_ind) > 0 iff N_D > 2!
    #   At N_D = 3 (e, mu, tau): net = +1/(96 pi^2) Lambda^2 = 1/(16 pi G_N) = M_Pl^2 / (16 pi)
    #   => Lambda^2 / (96 pi^2) = M_Pl^2 / (16 pi) => Lambda = sqrt(6 pi) M_Pl = 4.3416 M_Pl!
    nD_s = sp.Symbol("N_D", real=True)
    net_qed_coeff = sp.Rational(-1, 48) + nD_s * sp.Rational(1, 96)
    qed_threshold_nD = int(sp.solve(net_qed_coeff, nD_s)[0])  # exact 2
    # Check exact Lambda / M_Pl for N_D = 3 (net +1/96):
    lambda_over_mpl_nD3 = math.sqrt(6.0 * math.pi)
    # Check effective Dirac count needed to hit G_N at exact Lambda = M_Planck (1/(16 pi) = N_eff / (96 pi^2) => N_eff = 6 pi = 18.85):
    nD_net_at_exact_Mpl = 6.0 * math.pi

    # Vacuum energy cosmological-constant sign & regulator comparison:
    #   (i)  Sharp 3-momentum cutoff |k| <= Lambda: rho_vac = +(N_B - N_F) Lambda^4 / (16 pi^2)
    #   (ii) Same Euclidean proper-time determinant s >= 1/Lambda^2 used above:
    #        W_E|_vac = -(1/2) (N_B - N_F) int_{1/L^2}^oo (ds/s) (1/(16 pi^2 s^2)) = -(N_B - N_F) Lambda^4 / (64 pi^2)
    #        (before subtracting a vacuum counterterm; differs by -1/4 from sharp 3-momentum cutoff).
    # For QED (1 photon + 3 Dirac): N_B = 2, N_F = 12 => N_B - N_F = -10 != 0.
    qed_3lep_nB_minus_nF = 2 - 3 * 4

    passed = bool(
        all_s4_finite
        and max_c0_err < 1e-12
        and max_a1_err < 1e-11
        and max_nmax_drift < 1e-13
        and all(r["values_finite"] and r["symbolic_and_numeric_ginv_coeff_match"] for r in s4_records)
        and s4_records[0]["induces_positive_EH_coeff"]
        and s4_records[1]["induces_positive_EH_coeff"]
        and s4_records[2]["induces_negative_EH_coeff"]
        and qed_threshold_nD == 2
        and abs(lambda_over_mpl_nD3 - 4.3416075273496055) < 1e-12
        and qed_3lep_nB_minus_nF == -10
    )

    return {
        "module": "P14D",
        "passed": passed,
        "scope_note": (
            "Derives Sakharov's (1967) induced Einstein-Hilbert coefficient 1/(16 pi G_ind) directly "
            "from exact 4-sphere (S^4, R = 12/a^2) heat-kernel spectra via 4-point Richardson extrapolation "
            "(supplying exact c0 when extrapolating a1; proper-time UV cutoff s >= 1/Lambda^2; a full "
            "massless scalar determinant on compact S^4 needs a zero-mode prescription, leaving local "
            "coefficients unaffected). Under a common proper-time cutoff and zero bare Einstein term, "
            "real minimal Spin-0 scalars (+1/(192 pi^2)) and 4-component Spin-1/2 Dirac fermions "
            "(+1/(96 pi^2)) induce a positive EH coefficient (G_ind > 0), whereas 2-polarization Spin-1 "
            "Maxwell photons (transverse 1-form minus 1 nonzero scalar ghost, Tr(a1)/R = -2/3) induce "
            "a negative EH coefficient (-1/(48 pi^2), G_ind < 0). For 1 photon + N_D Dirac fermions, "
            "the combined EH coefficient is positive iff N_D > 2 (N_D = 3 matches G_N at Lambda = "
            "sqrt(6 pi) M_Pl = 4.34 M_Pl). These background-action coefficients alone do not establish "
            "dynamical spin-2 wave stability or a stable repulsive force. Honest CC wall: N_B - N_F = -10 "
            "for QED (1 photon + 3 Dirac); vacuum energy scales as +(N_B - N_F) Lambda^4 / (16 pi^2) "
            "under a sharp 3-momentum cutoff vs -(N_B - N_F) Lambda^4 / (64 pi^2) in the Euclidean "
            "proper-time determinant before a vacuum counterterm (Gibbs-Duhem cancellation is untested here)."
        ),
        "all_s4_values_finite": all_s4_finite,
        "max_s4_c0_abs_err": max_c0_err,
        "max_s4_a1_abs_err": max_a1_err,
        "max_s4_nmax_drift": max_nmax_drift,
        "s4_heat_kernel_records": s4_records,
        "qed_min_dirac_flavors_for_positive_EH_threshold": qed_threshold_nD,
        "qed_3lep_lambda_over_Mpl": lambda_over_mpl_nD3,
        "net_dirac_equiv_at_exact_Mpl": nD_net_at_exact_Mpl,
        "qed_3lep_nB_minus_nF": qed_3lep_nB_minus_nF,
    }


# =============================================================================
# Formatter & Main Driver
# =============================================================================

def format_stdout_from_results(results: dict[str, Any]) -> str:
    """Pure deterministic formatter reconstructing stdout byte-for-byte from JSON."""
    p14a = results["P14A"]
    p14b = results["P14B"]
    p14c = results["P14C"]
    p14d = results["P14D"]

    st_end = p14b["step_slab_records"][-1]
    h_tev = p14b["electron_hierarchy_records"][0]
    h_pl = p14b["electron_hierarchy_records"][1]
    s4 = p14d["s4_heat_kernel_records"]

    lines = [
        "=== PROBE 14: 3D WEYL SUPERFLUID, 4+1D DOMAIN-WALL BRANE, SCHWINGER 4:7 & SAKHAROV S^4 GRAVITY ===",
        f"script_sha256: {results['script_sha256']}",
        "",
        f"[P14A] 3D Chiral p-Wave Superfluid (3He-A) Weyl Nodes, Emergent Metric & Two Honest Kills: {'PASS' if p14a['passed'] else 'FAIL'}",
        f"  Berry monopoles N_3=+-1 (sym/aniso/max_err): {p14a['symbolic_berry_iso_density_exact']}/{p14a['symbolic_berry_aniso_chern_one']}/{p14a['max_bdg_flux_err']:.2e} | Emergent PG metric/det exact: {p14a['symbolic_emergent_metric_exact']}/{p14a['symbolic_det_g_inv_exact']}",
        f"  HONEST KILLS: raw 3He-A anisotropy = {p14a['raw_3HeA_anisotropy_ratio']:.0f}:1 | Axial A_eff breaks mass gauge inv ([M,Q_ax]!=0): {p14a['symbolic_axial_breaks_mass_gauge_inv']} vs Vector ([M,Q_vec]==0): {p14a['symbolic_vector_preserves_mass_gauge_inv']}",
        "",
        f"[P14B] 4+1D Finite-Thickness Domain-Wall Brane (Jackiw-Rebbi / Kaplan): {'PASS' if p14b['passed'] else 'FAIL'}",
        f"  Step-slab m/M0 = exp(-L sqrt(M0^2-m^2)): sym={p14b['symbolic_step_slab_exact']}, JR0={p14b['symbolic_jackiw_rebbi_zero_mode_exact']}, max ODE rel/abs err={p14b['max_step_slab_ode_rel_err']:.2e}/{p14b['max_step_slab_ode_abs_err']:.2e} ({p14b['ode_eval_count']} evals, {p14b['ode_failed_count']} failed)",
        f"  Smooth tanh slab (M0*a=0.25): decay slope={p14b['smooth_slab_exp_decay_slope']:.4f}, tail drift={p14b['max_smooth_slab_tail_drift']:.2e} | Chiral face pol(M0*L=10) = {st_end['chiral_pol_w_gt_0']:.6f}",
        f"  Input m_e=0.511 MeV inversion: M0=10 TeV -> M0*L={h_tev['M0_L_required_for_me']:.2f} | M0=M_Pl -> M0*L={h_pl['M0_L_required_for_me']:.2f} (continuum opens at E^2-p^2=M0^2)",
        "",
        f"[P14C] Sakharov-Schwinger Induced 4:7 Birefringence vs Spin-0 7:1 Kill & Scale E_c: {'PASS' if p14c['passed'] else 'FAIL'}",
        f"  Weak-field F^4 birefringence: Spin-1/2 Dirac kappa = {p14c['dirac_kappa_num']}/{p14c['dirac_kappa_den']} (4:7, exact={p14c['symbolic_dirac_s2_and_4to7_exact']}) vs Spin-0 scalar kappa = {p14c['scalar_kappa_num']}/{p14c['scalar_kappa_den']} (7:1 KILL, inverted {p14c['kappa_dirac_over_scalar_ratio']:.2f}x!)",
        f"  Schwinger magnetic L_eff(b): weak err(0.01)={p14c['mag_weak_001_rel_err']:.2e}, strong log err(1000)={p14c['mag_strong_1000_rel_err']:.2e} (drift={p14c['mag_max_grid_rel_drift']:.2e}) | Im L/m^4 scale E_c={p14c['E_schwinger_V_m']:.3e} V/m (E1/E0.1={p14c['breakdown_E1_over_E01_ratio']:.2e}x)",
        f"  Honest F^2 leading-log (1e at M_Pl): Delta(alpha^-1) = {p14c['induced_delta_alpha_inv_1e_at_planck']:.2f} ({100.0*p14c['induced_frac_of_137_1e_at_planck']:.2f}% of 137.04; needs sum Q_f^2 ~ {p14c['effective_sum_Qf2_needed_at_planck']:.2f} if zero bare term)",
        "",
        f"[P14D] Sakharov (1967) Induced EH Coefficient Derived Directly from Exact S^4 Heat Kernels: {'PASS' if p14d['passed'] else 'FAIL'}",
        f"  S^4 Richardson Tr(a1)/R (finite={p14d['all_s4_values_finite']}, max err={p14d['max_s4_a1_abs_err']:.2e}): Scalar {s4[0]['a1_exact_num']}/{s4[0]['a1_exact_den']} (+1/192, G_ind>0) | Dirac {s4[1]['a1_exact_num']}/{s4[1]['a1_exact_den']} (+1/96, G_ind>0) | Maxwell {s4[2]['a1_exact_num']}/{s4[2]['a1_exact_den']} (-1/48, NEGATIVE G_ind<0!)",
        f"  QED EH balance (1 photon + N_D Dirac): G_ind > 0 iff N_D > {p14d['qed_min_dirac_flavors_for_positive_EH_threshold']} | N_D=3 (e,mu,tau) hits G_N at Lambda = {p14d['qed_3lep_lambda_over_Mpl']:.4f} M_Pl | CC wall: N_B - N_F = {p14d['qed_3lep_nB_minus_nF']}",
        "",
        f"OVERALL: {results['modules_passed']}/4 PASS | all_modules_passed={results['all_modules_passed']} | run_valid={results['run_valid']} | all_modules_executed_ok={results['all_modules_executed_ok']}",
    ]
    return "\n".join(lines) + "\n"


def main() -> None:
    t0 = time.perf_counter()
    script_path = Path(__file__).resolve()
    script_sha256 = hashlib.sha256(script_path.read_bytes()).hexdigest()

    p14a = run_p14a()
    p14b = run_p14b()
    p14c = run_p14c()
    p14d = run_p14d()

    modules = [p14a, p14b, p14c, p14d]
    modules_passed = sum(1 for m in modules if m["passed"])
    all_modules_passed = bool(modules_passed == len(modules))
    all_modules_executed_ok = all(isinstance(m.get("passed"), bool) for m in modules)
    run_valid = bool(
        all_modules_executed_ok
        and p14a["symbolic_berry_aniso_chern_one"]
        and p14a["all_bdg_flux_finite"]
        and p14a["max_bdg_flux_err"] < 1e-12
        and p14a["max_bdg_flux_grid_drift"] < 1e-12
        and p14b["symbolic_step_slab_exact"]
        and p14b["all_ode_and_root_solvers_ok"]
        and p14b["ode_failed_count"] == 0
        and p14b["max_step_slab_ode_rel_err"] < 1e-11
        and p14b["max_step_slab_ode_abs_err"] < 1e-12
        and p14c["symbolic_dirac_s2_and_4to7_exact"]
        and p14c["all_mag_values_finite"]
        and p14c["mag_max_grid_rel_drift"] < 1e-12
        and p14d["all_s4_values_finite"]
        and all(
            r["values_finite"] and r["symbolic_and_numeric_ginv_coeff_match"]
            for r in p14d["s4_heat_kernel_records"]
        )
        and p14d["s4_heat_kernel_records"][0]["induces_positive_EH_coeff"]
        and p14d["s4_heat_kernel_records"][1]["induces_positive_EH_coeff"]
        and p14d["s4_heat_kernel_records"][2]["induces_negative_EH_coeff"]
        and p14d["max_s4_a1_abs_err"] < 1e-11
        and p14d["max_s4_nmax_drift"] < 1e-13
    )
    elapsed_sec = time.perf_counter() - t0

    results = {
        "probe": "probe14_3d_weyl_dirac_brane_medium",
        "script_path": str(script_path),
        "script_sha256": script_sha256,
        "elapsed_sec": elapsed_sec,
        "modules_passed": modules_passed,
        "all_modules_passed": all_modules_passed,
        "all_modules_executed_ok": all_modules_executed_ok,
        "run_valid": run_valid,
        "P14A": p14a,
        "P14B": p14b,
        "P14C": p14c,
        "P14D": p14d,
    }

    out_dir = script_path.parent.parent / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    json_path = out_dir / "probe14_3d_weyl_dirac_brane_medium_results.json"
    stdout_path = out_dir / "probe14_3d_weyl_dirac_brane_medium_stdout.txt"

    json_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    stdout_text = format_stdout_from_results(results)
    stdout_path.write_text(stdout_text, encoding="utf-8")
    print(stdout_text, end="")


if __name__ == "__main__":
    main()
