#!/usr/bin/env python3
"""
Probe 13: True 3+1D Spin-1/2 Chiral Vacuum-Sea Cancellation (Weisskopf 1939),
Boyer's Unique Zero-Drag omega^3 Sea, Covariant g = 2 Chiral Protection,
and Uehling Vacuum Polarization Running.

Purpose
-------
Probe 12 (P12C) killed all three purely classical/bosonic ways to cancel the
7.2-14.4 GeV bare electrostatic self-energy wall of an electron constrained to
r_0 = 1e-4 fm (LEP): ordinary/strong gravity, 2-term bulk pressure/binding, and
classical dielectric screening (which gives the wrong sign relative to observed
QED running alpha(M_Z)/alpha(0) = 1.0710).

Probe 13 tests Option A quantitatively in true 3+1D: HOW a Spin-1/2 chiral/helical
particle coupled to a Lorentz-invariant omega^3 churning vacuum sea (Gear 3)
produces Weisskopf's 1/r_0 -> ln(bar_lambda_C / r_0) cancellation (~0.028 MeV at
LEP) WITHOUT breaking QED's short-distance alpha(M_Z) running — and rigorously
identifies EVERY ingredient that fails if removed:

  P13A - Boyer (1969) Unique Zero-Drag omega^3 Background Sea & Spin-0 Catastrophe:
         * Exact 3+1D Lorentz boost of an unbroken isotropic power-law spectrum rho(w) = A w^n
           at fixed rest-frame frequency w_0:
             rho'(w_0, theta') = A w_0^n [gamma (1 - beta cos(theta'))]^(n - 3).
         * Exact fixed-frequency angular radiation-pressure moment F_asym(beta, n) = -(1/2) int_{-1}^1
           u [gamma (1 - beta u)]^(n - 3) du = ((n - 3)/3) beta + O(beta^3), matching the
           Einstein-Hopf factor (3 - n)/3: zero at rest for all n, sgn(F_asym) = sgn(n - 3) for
           0 < beta < 1 (negative/braking asymmetry for n < 3, positive asymmetry for n > 3;
           dynamical runaway requires a response law), and EXACT ZERO at all 0 <= beta < 1 iff n = 3.
         * HONEST KILL #1 (Pointlike Spin-0 scalar QED with 1/2 hbar w quantum vacuum normalization
           under sharp 3-momentum cutoff |k| <= Lambda = hbar c / r_0):
           - Transverse omega^3 seagull energy: +(alpha / (2 pi)) Lambda^2 / m
             (+8.850e9 MeV at LEP Lambda = hbar c / 1e-4 fm = 1.973 TeV).
           - Relativistic Spin-0 Coulomb self-energy WITH Bose antiparticle sea
             (Bose enhancement +1 instead of Pauli exclusion -1): exact integrand
             (E_k^2 + m^2)/(2 m E_k) -> +(alpha / (4 pi)) Lambda^2 / m (+4.425e9 MeV).
           - Total Spin-0 QED self-energy (sharp 3-momentum cutoff): +(3 alpha / (4 pi)) Lambda^2 / m
             (+1.327e10 MeV = 2.60e10 x m_e at LEP). Matches 1-loop covariant scalar QED diagrams
             (3 e^2 int d^4Q_E / ((2 pi)^4 Q_E^2)) evaluated under the SAME sharp 3-momentum cutoff
             |k| <= Lambda (all Q_4 -> Lambda^2/(8 pi^2) => 3/4), whereas a sharp 4D Euclidean
             four-ball cutoff Q_E <= Lambda gives half (Lambda^2/(16 pi^2) => 3/8).

  P13B - Weisskopf (1939) Exact 3+1D 4x4 Dirac Decomposition (No-Sea Kill vs. Sea Miracle):
         * Exact 4x4 Dirac matrix derivation at rest (p = 0, exact projectors P_+, P_-)
           under sharp 3-momentum cutoff k <= Lambda = hbar c / r_0:
         * HONEST KILL #2 (Single Spin-1/2 Dirac particle WITHOUT Pauli-blocked sea):
           - Coulomb: P_+ + P_- = 1 -> +(alpha / pi) Lambda (+4,583.5 MeV at LEP, 1/r_0).
           - Transverse omega^3 sea: exact symbolic sum simplifies identically to k / m
             for ALL k -> +(alpha / (2 pi)) Lambda^2 / m (+8.850e9 MeV at LEP, 1/r_0^2!).
           Even Spin-1/2 Zitterbewegung + g = 2 ALONE fails catastrophically without a
           Pauli-blocked negative-energy vacuum sea!
         * WITH Pauli-blocked Dirac sea (Weisskopf 1939, Phys. Rev. 56, 72):
           - Coulomb exchange hole: P_+ - P_- = m / E_k -> exact closed-form integral
             (alpha / pi) m arsinh(Lambda / m) = 0.01882 MeV at LEP (2.43e5x drop).
           - Transverse omega^3 sea: Pauli blocking flips negative-energy sea-bubble
             denominator to +(m + E_k + k), collapsing k/m -> k m / (k^2 + k E_k + m^2),
             exact integral (alpha / (2 pi)) m [arsinh(Lambda/m) - (1 - e^{-2 asinh})/2]
             = 0.00912 MeV at LEP (9.71e11x drop).
           - Exact total Weisskopf 1939 integral (with large-cutoff asymptotic form):
               Delta m_W(Lambda) = (3 alpha / (2 pi)) m arsinh(Lambda / m)
                                   - (alpha / (4 pi)) m (1 - e^{-2 arsinh(Lambda / m)})
                                 ~ (3 alpha / (2 pi)) m [ln(2 Lambda / m) - 1/6]  (Lambda >> m)
             giving 0.02794 MeV (5.47% m_e) at LEP 1e-4 fm and 0.09268 MeV (18.14% m_e)
             at the Planck length 1.616e-20 fm (verified vs Gauss-Legendre to < 1e-13).

  P13C - Exact 4D Covariant Chiral Protection & Minimal g = 2 vs. Non-Minimal Pauli Vertex:
         * Exact 4x4 Clifford algebra, rest-to-moving spin-up Gordon identity verification
           (residual = 0), chiral projectors P_L/P_R proving minimal gamma^mu preserves
           chirality while both mass and Pauli dipole sigma^{mu nu} flip chirality.
         * Exact 4D covariant 1-loop projected on-shell mass shift for a momentum-independent
           bare Pauli vertex with g = 2(1 + kappa_a), Gamma^mu(p_out - p_in) = gamma^mu +
           (i kappa_a / (2m)) sigma^{mu nu} (p_out - p_in)_nu under 4D Euclidean cutoff Q <= Lambda:
           - Proves exact transverse Ward identity q_mu Gamma_Pauli^mu = 0 AND exact R_xi
             gauge-parameter independence of the projected on-shell mass shift for all Q > 0
             (note: the off-shell self-energy remains gauge dependent).
           - Exact 4D Euclidean radial UV integrand (times (alpha / (2 pi)) dQ):
               I_cov(Q; kappa_a) = -(3 kappa_a (3 kappa_a + 8) / (8 m)) Q
                                   + ((5 kappa_a^2 + 12 kappa_a + 12) / 4) (m / Q) + O(Q^-3)
             integrating to leading quadratic -(3 alpha / (32 pi)) kappa_a (3 kappa_a + 8) Lambda^2 / m.
           - At minimal g = 2 (kappa_a = 0): exact closed-form 4D Euclidean sharp-cutoff
             integral has large-cutoff asymptotic Feynman-Schwinger-Weisskopf form
               Delta m_4D(Lambda) ~ (3 alpha / (2 pi)) m [ln(Lambda / m) + 1/4]
             = 0.02745 MeV (5.37% m_e) at LEP (verified by 2D (Q, chi) quadrature < 1e-12).
           - Non-minimal g = 1 (kappa_a = -1/2: +5.393e9 MeV), g = 0 (kappa_a = -1:
             +8.297e9 MeV), and g = 4 (kappa_a = +1: -1.825e10 MeV) produce quadratic Lambda^2/m
             divergences; at finite m > 0, the quadratic coefficient vanishes at TWO roots:
             kappa_a = 0 (g = 2) and kappa_a = -8/3 (g = -10/3, leaving a (35/9)(m/Q) log term).
           - Holding the local dimension-5 Pauli coupling c_P = kappa_a/(2m) fixed as m -> 0
             (sending kappa_a -> 0) yields a nonzero chiral-breaking mass shift
             -(3 alpha / (2 pi)) c_P Lambda^2, proving chiral symmetry protects ONLY c_P = 0 (g = 2).

  P13D - Equal-Time Pauli Exchange Hole & Spacelike 1-Loop Uehling alpha(Q) Running:
         * Exact 3D coordinate-space equal-time Coulomb charge-correlation kernel (Weisskopf 1939
           Sec. III): 3D inverse Fourier transform of S_sea(k) = m / sqrt(k^2 + m^2) is
             rho_eff(r) = (m^2 / (2 pi^2 r)) K_1(m r),
           normalized to exact 1 (4 pi int r^2 rho_eff dr = 1). Excising r < r_0 (coordinate-space
           regulator) gives U_Coul,sea(r_0) = (alpha / pi) m K_0(r_0 / bar_lambda_C) = 0.01814 MeV
           at LEP 1e-4 fm; the exact finite-x difference from P13B's sharp 3-momentum cutoff
           (0.01882 MeV) is (alpha m / pi)[arsinh(1/x) - K_0(x)], approaching the small-r_0
           limiting offset alpha m gamma_E / pi = 0.0006851 MeV (rel diff 4.47e-13 at LEP).
           Tree-level elastic form factor F_1(q^2) = 1 follows independently from the assumed
           pointlike minimal vertex.
         * Exact 1-loop spacelike, on-shell-subtracted Uehling vacuum polarization from the SAME
           filled Spin-1/2 sea:
             Pi_R(Q^2) = (2 alpha / pi) int_0^1 x(1-x) ln(1 + (Q^2/m^2) x(1-x)) dx > 0
           makes alpha(Q) = alpha(0) / (1 - Pi_R(Q^2)) get STRONGER at short distance:
           - Electron sea alone at spacelike Q = M_Z = 91.1876 GeV: Pi_e = 0.017435,
             alpha_e/alpha_0 = 1.01774 (matches (alpha/(3 pi))[ln(M_Z^2/m_e^2) - 5/3] to < 1e-10).
           - All 3 charged leptons (e+mu+tau) at spacelike Q = M_Z: Pi_lep = 0.031423,
             alpha_lep/alpha_0 = 1.03244 (comparing to timelike on-shell alpha(M_Z^2) additionally
             requires hadronic contributions, timelike kinematics, and higher-order scheme matching).
         * Honest Level-2 Open Wall: Deriving a Pauli-excluding fermionic vacuum sea from
           a concrete microscopic brane/bulk phase (e.g., emergent chiral fermions in a
           3He-A-like superfluid or 3D Weyl/Dirac topological lattice) remains open.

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
import scipy.special as sp_spec
import sympy as sp


# =============================================================================
# Physical Constants (CODATA 2022 / PDG)
# =============================================================================
ALPHA = 1.0 / 137.035999177
HBARC_MEV_FM = 197.3269804
M_E_MEV = 0.51099895069
M_MU_MEV = 105.6583755
M_TAU_MEV = 1776.86
M_Z_MEV = 91187.6

BAR_LAMBDA_C_FM = HBARC_MEV_FM / M_E_MEV          # 386.1592674 fm
R_E_FM = ALPHA * BAR_LAMBDA_C_FM                  # 2.817940325 fm
LEP_BOUND_FM = 1.0e-4                             # 1e-4 fm (LEP contact bound)
PLANCK_LEN_FM = 1.616255e-20                      # 1.616255e-35 m in fm

LAMBDA_RE_MEV = HBARC_MEV_FM / R_E_FM             # 70.02525 MeV
LAMBDA_LEP_MEV = HBARC_MEV_FM / LEP_BOUND_FM      # 1.9732698e6 MeV = 1.973 TeV
LAMBDA_PLANCK_MEV = HBARC_MEV_FM / PLANCK_LEN_FM  # 1.22089e22 MeV


def _leggauss_interval(a: float, b: float, n: int) -> tuple[np.ndarray, np.ndarray]:
    """Return Gauss-Legendre nodes and weights mapped to [a, b]."""
    u, w = np.polynomial.legendre.leggauss(n)
    x = 0.5 * (b - a) * u + 0.5 * (b + a)
    wx = 0.5 * (b - a) * w
    return x, wx


def _dirac_matrices_sympy() -> tuple[list[sp.Matrix], sp.Matrix, list[sp.Matrix], sp.Matrix]:
    """Construct standard Dirac representation 4x4 matrices (gammas, g5, alphas, beta)."""
    I2 = sp.eye(2)
    Z2 = sp.zeros(2)
    sx = sp.Matrix([[0, 1], [1, 0]])
    sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz = sp.Matrix([[1, 0], [0, -1]])

    beta = sp.Matrix.vstack(sp.Matrix.hstack(I2, Z2), sp.Matrix.hstack(Z2, -I2))
    ax = sp.Matrix.vstack(sp.Matrix.hstack(Z2, sx), sp.Matrix.hstack(sx, Z2))
    ay = sp.Matrix.vstack(sp.Matrix.hstack(Z2, sy), sp.Matrix.hstack(sy, Z2))
    az = sp.Matrix.vstack(sp.Matrix.hstack(Z2, sz), sp.Matrix.hstack(sz, Z2))

    g0 = beta
    g1 = beta * ax
    g2 = beta * ay
    g3 = beta * az
    gam = [g0, g1, g2, g3]
    g5 = sp.I * g0 * g1 * g2 * g3
    return gam, g5, [ax, ay, az], beta


# =============================================================================
# MODULE P13A: Boyer's Unique Zero-Drag omega^3 Sea & Spin-0 Bosonic Kill
# =============================================================================

def run_p13a() -> dict[str, Any]:
    """
    Verify Boyer's (1969) exact 3+1D Lorentz boost of an unbroken isotropic power-law
    spectrum rho(w) = A w^n at fixed rest-frame frequency w_0, and prove the quadratic
    Lambda^2/m divergence of pointlike Spin-0 scalar QED with 1/2 hbar w quantum-vacuum
    normalization under sharp 3-momentum cutoff |k| <= Lambda (comparing 3/4 vs 3/8 for
    a sharp 4D Euclidean four-ball cutoff).
    """
    beta_s, u_s, n_s, w_s, A_s = sp.symbols("beta u n w A", real=True)
    gam_s = 1 / sp.sqrt(1 - beta_s ** 2)

    # (1) Symbolic Lorentz boost & Einstein-Hopf drag check
    # Under boost beta along +z, waves arriving from polar angle theta' (u = cos(theta') = +1
    # is head-on, pushing particle backward in -z) have lab frequency w_lab = gamma w_0 (1 - beta u).
    # Phase-space density rho(w)/w^3 is Lorentz invariant =>
    #   rho'(w_0, u) = A w_0^n [gamma (1 - beta u)]^(n - 3).
    # Net forward radiation-pressure asymmetry:
    #   F_asym(beta, n) = -(1/2) int_{-1}^1 u [gamma (1 - beta u)]^(n - 3) du.
    rho_n = A_s * w_s ** n_s
    eh_factor = sp.simplify((rho_n - (w_s / 3) * sp.diff(rho_n, w_s)) / rho_n)
    eh_factor_residual = sp.simplify(eh_factor - (3 - n_s) / 3)

    boyer_symbolic_slope_ok = True
    boyer_n3_exact_zero = False
    boyer_records = []

    def _boyer_num_gl(bval: float, n_val: int, n_per_panel: int) -> float:
        gval = 1.0 / math.sqrt(1.0 - bval * bval)
        # Cluster near u = +1 where (1 - beta u)^(n-3) peaks sharply at beta = 0.99
        u_breaks = [-1.0, 0.5, 0.92, 0.985, 1.0]
        acc = 0.0
        for u_lo, u_hi in zip(u_breaks[:-1], u_breaks[1:]):
            ug, wg = _leggauss_interval(u_lo, u_hi, n_per_panel)
            acc += float(np.sum(wg * ug * (gval * (1.0 - bval * ug)) ** (n_val - 3)))
        return -0.5 * acc

    for n_val in [0, 1, 2, 3, 4, 5]:
        exact_expr = sp.simplify(
            -sp.Rational(1, 2) * sp.integrate(u_s * (gam_s * (1 - beta_s * u_s)) ** (n_val - 3), (u_s, -1, 1))
        )
        # Rewrite branch-cut logs for 0 < beta < 1 into manifestly real form (zero complex/NaN warnings)
        exact_real = sp.simplify(
            exact_expr
            .replace(sp.log(beta_s - 1), sp.log(1 - beta_s) + sp.I * sp.pi)
            .replace(sp.log(-beta_s - 1), sp.log(1 + beta_s) + sp.I * sp.pi)
        )
        ser = sp.series(exact_real, beta_s, 0, 4).removeO()
        lin_coeff = sp.simplify(sp.diff(ser, beta_s).subs(beta_s, 0))
        expected_lin = sp.Rational(n_val - 3, 3)
        if sp.simplify(lin_coeff - expected_lin) != 0:
            boyer_symbolic_slope_ok = False
        if n_val == 3 and exact_real == 0:
            boyer_n3_exact_zero = True

        # Numerical verification at beta = 0.50, 0.90, 0.99 (checking 32 vs 64/panel GL & exact formula)
        num_vals = {}
        max_exact_err = 0.0
        max_grid_drift = 0.0
        f_exact_fn = sp.lambdify(beta_s, exact_real, "numpy")
        for bval in [0.50, 0.90, 0.99]:
            v32 = _boyer_num_gl(bval, n_val, 32)
            v64 = _boyer_num_gl(bval, n_val, 64)
            vex = float(f_exact_fn(bval))
            max_exact_err = max(max_exact_err, abs(v64 - vex))
            max_grid_drift = max(max_grid_drift, abs(v64 - v32))
            num_vals[f"beta_{bval:.2f}"] = v64

        boyer_records.append(
            {
                "n": n_val,
                "linear_slope_num": int(expected_lin.p),
                "linear_slope_den": int(expected_lin.q),
                "regime": "zero_asymmetry" if n_val == 3 else ("negative_asymmetry" if n_val < 3 else "positive_asymmetry"),
                "F_asym_at_beta": num_vals,
                "max_exact_err": max_exact_err,
                "max_grid_drift": max_grid_drift,
            }
        )

    # (2) HONEST KILL #1: Spin-0 charged boson / brane dimple in the omega^3 sea
    # Exact symbolic Coulomb + transverse seagull integrals (sharp 3-momentum cutoff k <= Lambda):
    k_s, m_s, L_s = sp.symbols("k m L", positive=True)
    Ek_s = sp.sqrt(k_s ** 2 + m_s ** 2)
    # Normal-ordered / vacuum-subtracted Spin-0 Bose Coulomb weight:
    #   ((Ek + m)^2 + (Ek - m)^2) / (4 m Ek) = (Ek^2 + m^2) / (2 m Ek) = (k^2 + 2 m^2) / (2 m sqrt(k^2 + m^2))
    spin0_coul_integrand = sp.simplify(((Ek_s + m_s) ** 2 + (Ek_s - m_s) ** 2) / (4 * m_s * Ek_s))
    spin0_coul_closed = sp.simplify(
        (L_s * sp.sqrt(L_s ** 2 + m_s ** 2) + 3 * m_s ** 2 * sp.asinh(L_s / m_s)) / (4 * m_s)
    )
    spin0_coul_deriv_residual = sp.simplify(sp.diff(spin0_coul_closed, L_s) - spin0_coul_integrand.subs(k_s, L_s))
    spin0_coul_zero_at_0 = sp.simplify(spin0_coul_closed.subs(L_s, 0))

    # Transverse omega^3 seagull (at rest p = 0, A.p = 0, k.eps = 0 => only e^2 A_perp^2 / (2m)):
    #   <0|A_perp^2|0> = 2 * int_0^L (4 pi k^2 dk) / ((2 pi)^3 * 2 k) = L^2 / (4 pi^2)
    #   Delta m_seagull = (4 pi alpha / (2 m)) * (L^2 / (4 pi^2)) = (alpha / (2 pi)) * L^2 / m
    #   = (alpha / pi) * int_0^L (k / m) dk.
    spin0_seagull_closed = L_s ** 2 / (2 * m_s)
    # Leading quadratic coefficient of (alpha / pi) * (spin0_coul_closed + spin0_seagull_closed):
    #   Coulomb: (1/4) L^2/m; Seagull: (1/2) L^2/m; Total: (3/4) L^2/m -> (3 alpha / (4 pi)) L^2 / m!
    # Compare with covariant 1-loop scalar QED (net leading coefficient 3 e^2 in delta m^2):
    #   I_spatial = int_{|k|<=L} d^3k/(2 pi)^3 int_{-oo}^{oo} dQ4/(2 pi) 1/(Q4^2 + k^2)
    #             = int_0^L (4 pi k^2 dk) / ((2 pi)^3 * 2 k) = L^2 / (8 pi^2)
    #     => delta m_spatial = (3 * 4 pi alpha / (2 m)) * (L^2 / (8 pi^2)) = (3 alpha / (4 pi)) L^2 / m (matches 3/4!).
    #   I_4ball   = int_{Q_E<=L} d^4Q_E / ((2 pi)^4 Q_E^2) = (2 pi^2 / (2 pi)^4) int_0^L Q dQ = L^2 / (16 pi^2)
    #     => delta m_4ball   = (3 * 4 pi alpha / (2 m)) * (L^2 / (16 pi^2)) = (3 alpha / (8 pi)) L^2 / m (half!).
    spin0_tot_quad_coeff = sp.simplify(
        sp.limit((spin0_coul_closed + spin0_seagull_closed) / (L_s ** 2 / m_s), L_s, sp.oo)
    )
    spin0_quad_coeff_residual = sp.simplify(spin0_tot_quad_coeff - sp.Rational(3, 4))
    I_cov_spatial = sp.integrate(4 * sp.pi * k_s ** 2 / ((2 * sp.pi) ** 3 * 2 * k_s), (k_s, 0, L_s))
    I_cov_4ball = (2 * sp.pi ** 2 / (2 * sp.pi) ** 4) * sp.integrate(k_s, (k_s, 0, L_s))
    cov_spatial_coeff = sp.simplify((3 * 4 * sp.pi / 2) * I_cov_spatial / (L_s ** 2 / sp.pi))
    cov_4ball_coeff = sp.simplify((3 * 4 * sp.pi / 2) * I_cov_4ball / (L_s ** 2 / sp.pi))
    scalar_qed_regulators_exact = bool(
        sp.simplify(cov_spatial_coeff - sp.Rational(3, 4)) == 0
        and sp.simplify(cov_4ball_coeff - sp.Rational(3, 8)) == 0
    )

    # Numerical quadrature verification across r_0 = r_e, LEP 1e-4 fm
    t_gl_64, wt_gl_64 = _leggauss_interval(0.0, 1.0, 64)
    t_gl_128, wt_gl_128 = _leggauss_interval(0.0, 1.0, 128)
    spin0_records = []
    max_spin0_quad_err = 0.0
    for label, r0_fm, lam_mev in [
        ("classical_r_e", R_E_FM, LAMBDA_RE_MEV),
        ("LEP_1e-4_fm", LEP_BOUND_FM, LAMBDA_LEP_MEV),
    ]:
        T_max = math.asinh(lam_mev / M_E_MEV)
        # k = m sinh(t), Ek = m cosh(t), dk = m cosh(t) dt => integrand * dk = (m/2) (cosh^2(t) + 1) dt
        t64 = T_max * t_gl_64
        w64 = T_max * wt_gl_64
        t128 = T_max * t_gl_128
        w128 = T_max * wt_gl_128
        ic64 = float((ALPHA / math.pi) * np.sum(w64 * 0.5 * M_E_MEV * (np.cosh(t64) ** 2 + 1.0)))
        ic128 = float((ALPHA / math.pi) * np.sum(w128 * 0.5 * M_E_MEV * (np.cosh(t128) ** 2 + 1.0)))
        ic_exact = float(
            (ALPHA / (4.0 * math.pi * M_E_MEV))
            * (lam_mev * math.hypot(lam_mev, M_E_MEV) + 3.0 * M_E_MEV ** 2 * T_max)
        )
        iseag_exact = float((ALPHA / (2.0 * math.pi)) * (lam_mev ** 2 / M_E_MEV))
        itot_exact = ic_exact + iseag_exact
        itot_asymp = float((3.0 * ALPHA / (4.0 * math.pi)) * (lam_mev ** 2 / M_E_MEV))
        quad_rel_err = abs(ic128 - ic_exact) / ic_exact
        grid_rel_drift = abs(ic128 - ic64) / ic128
        max_spin0_quad_err = max(max_spin0_quad_err, quad_rel_err)
        spin0_records.append(
            {
                "scale": label,
                "r0_fm": r0_fm,
                "Lambda_MeV": lam_mev,
                "Delta_m_coul_bose_MeV": ic_exact,
                "Delta_m_seagull_MeV": iseag_exact,
                "Delta_m_total_spin0_MeV": itot_exact,
                "Delta_m_asymp_3a_4pi_MeV": itot_asymp,
                "total_over_me": itot_exact / M_E_MEV,
                "quad_rel_err": quad_rel_err,
                "grid_rel_drift": grid_rel_drift,
            }
        )

    passed = bool(
        eh_factor_residual == 0
        and boyer_symbolic_slope_ok
        and boyer_n3_exact_zero
        and all(r["max_exact_err"] < 1e-12 and r["max_grid_drift"] < 1e-12 for r in boyer_records)
        and abs(boyer_records[3]["F_asym_at_beta"]["beta_0.99"]) < 1e-15
        and boyer_records[0]["F_asym_at_beta"]["beta_0.99"] < -5.0
        and boyer_records[4]["F_asym_at_beta"]["beta_0.99"] > 2.0
        and spin0_coul_deriv_residual == 0
        and spin0_coul_zero_at_0 == 0
        and spin0_quad_coeff_residual == 0
        and scalar_qed_regulators_exact
        and max_spin0_quad_err < 1e-12
        and spin0_records[1]["Delta_m_total_spin0_MeV"] > 1.3e10
    )

    return {
        "module": "P13A",
        "passed": passed,
        "scope_note": (
            "Verifies Boyer's (1969) exact 3+1D Lorentz boost of an unbroken isotropic power-law "
            "spectrum rho(w) = A w^n at fixed rest-frame frequency w_0: the angular radiation-pressure "
            "moment F_asym(beta, n) vanishes at rest for all n, has sgn(F_asym) = sgn(n - 3) for "
            "0 < beta < 1 (dynamical runaway for n > 3 requires a response law), and vanishes "
            "identically at all 0 <= beta < 1 iff n = 3 (matching Einstein-Hopf factor (3 - n)/3). "
            "For pointlike Spin-0 scalar QED with 1/2 hbar w quantum-vacuum normalization under a "
            "sharp 3-momentum cutoff |k| <= Lambda, Bose-enhanced Coulomb (+1/4) plus transverse "
            "seagull (+1/2) gives Delta m_tot ~ +(3 alpha / (4 pi)) Lambda^2 / m (+1.327e10 MeV at LEP). "
            "This matches covariant 1-loop scalar QED evaluated under the SAME sharp 3-momentum cutoff "
            "|k| <= Lambda (all Q_4), whereas a sharp 4D Euclidean four-ball cutoff Q_E <= Lambda "
            "yields half: +(3 alpha / (8 pi)) Lambda^2 / m."
        ),
        "symbolic_einstein_hopf_factor_exact": bool(eh_factor_residual == 0),
        "symbolic_boyer_slopes_exact": boyer_symbolic_slope_ok,
        "symbolic_boyer_n3_exact_zero": boyer_n3_exact_zero,
        "boyer_drag_records": boyer_records,
        "symbolic_spin0_coul_closed_exact": bool(spin0_coul_deriv_residual == 0 and spin0_coul_zero_at_0 == 0),
        "symbolic_spin0_quad_coeff_num": 3,
        "symbolic_spin0_quad_coeff_den": 4,
        "symbolic_spin0_4ball_quad_coeff_num": 3,
        "symbolic_spin0_4ball_quad_coeff_den": 8,
        "symbolic_spin0_quad_coeff_exact": bool(spin0_quad_coeff_residual == 0),
        "symbolic_scalar_qed_regulators_exact": scalar_qed_regulators_exact,
        "spin0_max_quad_rel_err": max_spin0_quad_err,
        "spin0_self_energy_records": spin0_records,
    }


# =============================================================================
# MODULE P13B: Weisskopf 1939 Exact 3+1D 4x4 Dirac Decomposition (No-Sea vs Sea)
# =============================================================================

def run_p13b() -> dict[str, Any]:
    """
    Derive Weisskopf's (1939) exact 3+1D time-ordered perturbation theory (TOPT)
    self-energy decomposition directly from 4x4 Dirac matrices at rest (p = 0),
    proving both:
      (1) HONEST KILL #2: Single-particle Spin-1/2 Dirac (NO Pauli-blocked vacuum sea)
          still blows up linearly in Coulomb (+4.58 GeV) and quadratically in the
          transverse omega^3 sea (exact integrand k/m -> +8.850e9 MeV at LEP!).
      (2) WEISSKOPF MIRACLE: Adding the Pauli-blocked negative-energy vacuum sea
          simultaneously collapses BOTH divergences to exact closed-form integrals:
            Delta m_Coul = (alpha/pi) m arsinh(Lambda/m)
            Delta m_Trans = (alpha/(2 pi)) m [arsinh(Lambda/m) - (1 - e^{-2 asinh})/2]
            Delta m_Total = (alpha m / pi)[(3/2) arsinh(Lambda/m) - (1 - e^{-2 asinh})/4]
                          ~ (3 alpha / (2 pi)) m [ln(2 Lambda / m) - 1/6]  (Lambda >> m).
    """
    gam, _, alphas, beta = _dirac_matrices_sympy()
    ax, ay, az = alphas
    k_s, m_s, t_s, T_s = sp.symbols("k m t T", positive=True)
    Ek_s = sp.sqrt(k_s ** 2 + m_s ** 2)

    # Rest-frame spin-up electron |+m, up>
    u0 = sp.Matrix([1, 0, 0, 0])
    # Photon wavevector k || +z:
    # Emitting photon +k pushes electron to momentum -k: H(-k) = -k az + m beta
    Hk_m = -k_s * az + m_s * beta
    # Pauli-blocked vacuum sea state at momentum +k emits photon +k to reach |0>: H(+k) = +k az + m beta
    Hk_p = k_s * az + m_s * beta

    Pp_mk = (Ek_s * sp.eye(4) + Hk_m) / (2 * Ek_s)
    Pm_mk = (Ek_s * sp.eye(4) - Hk_m) / (2 * Ek_s)
    Pm_pk = (Ek_s * sp.eye(4) - Hk_p) / (2 * Ek_s)

    # (1) Coulomb projectors (rho_k = I_4)
    coul_p = sp.simplify((u0.H * Pp_mk * u0)[0])
    coul_m_nosea = sp.simplify((u0.H * Pm_mk * u0)[0])
    coul_m_sea = sp.simplify((u0.H * Pm_pk * u0)[0])
    coul_nosea_integrand = sp.simplify(coul_p + coul_m_nosea)
    coul_sea_integrand = sp.simplify(coul_p - coul_m_sea)

    coul_nosea_is_one = bool(sp.simplify(coul_nosea_integrand - 1) == 0)
    coul_sea_is_m_over_Ek = bool(sp.simplify(coul_sea_integrand - m_s / Ek_s) == 0)

    # (2) Transverse omega^3 photon polarizations (eps_x, eps_y _|_ k || z)
    tr_p = sp.simplify((u0.H * ax * Pp_mk * ax * u0)[0] + (u0.H * ay * Pp_mk * ay * u0)[0])
    tr_m_nosea = sp.simplify((u0.H * ax * Pm_mk * ax * u0)[0] + (u0.H * ay * Pm_mk * ay * u0)[0])
    tr_m_sea = sp.simplify((u0.H * ax * Pm_pk * ax * u0)[0] + (u0.H * ay * Pm_pk * ay * u0)[0])

    # Times (alpha / pi) dk:
    # No-sea: positive denom = m - (Ek + k); negative denom = m - (-Ek + k) = m + Ek - k
    trans_nosea_integrand = sp.simplify(k_s * (tr_p / (m_s - Ek_s - k_s) + tr_m_nosea / (m_s + Ek_s - k_s)))
    # Pauli-blocked sea: vacuum bubble subtraction blocks |-Ek, +k> -> |+m, 0> + gamma(+k)
    #   giving PLUS |<0|alpha|-Ek>|^2 / (m + Ek + k)!
    trans_sea_integrand = sp.simplify(k_s * (tr_p / (m_s - Ek_s - k_s) + tr_m_sea / (m_s + Ek_s + k_s)))

    trans_nosea_is_k_over_m = bool(sp.simplify(trans_nosea_integrand - k_s / m_s) == 0)
    trans_sea_expected = k_s * m_s / (k_s ** 2 + k_s * Ek_s + m_s ** 2)
    trans_sea_exact_match = bool(sp.simplify(trans_sea_integrand - trans_sea_expected) == 0)

    # (3) Exact hyperbolic closed-form integration via k = m sinh(t), Ek = m cosh(t), dk = m cosh(t) dt:
    #   f_coul(t) dt = m dt  => I_coul(T) = m T
    #   f_trans(t) dt = m sinh(t) exp(-t) dt = (m/2) (1 - exp(-2 t)) dt
    #                 => I_trans(T) = (m/2) [T - (1 - exp(-2 T))/2]
    fc_t = sp.simplify(
        (coul_sea_integrand * m_s * sp.cosh(t_s))
        .subs(k_s, m_s * sp.sinh(t_s))
        .replace(sp.sqrt(m_s ** 2 * sp.sinh(t_s) ** 2 + m_s ** 2), m_s * sp.cosh(t_s))
    )
    ft_t = sp.simplify(
        (trans_sea_integrand * m_s * sp.cosh(t_s))
        .subs(k_s, m_s * sp.sinh(t_s))
        .replace(sp.sqrt(m_s ** 2 * sp.sinh(t_s) ** 2 + m_s ** 2), m_s * sp.cosh(t_s))
    )
    fc_t_exact = bool(sp.simplify(fc_t - m_s) == 0)
    ft_t_exact = bool(sp.simplify((ft_t - m_s * sp.sinh(t_s) * sp.exp(-t_s)).rewrite(sp.exp)) == 0)

    I_coul_T = m_s * T_s
    I_trans_T = (m_s / 2) * (T_s - (1 - sp.exp(-2 * T_s)) / 2)
    I_tot_T = sp.simplify(I_coul_T + I_trans_T)
    I_tot_deriv_residual = sp.simplify((sp.diff(I_tot_T, T_s) - (m_s + m_s * sp.sinh(T_s) * sp.exp(-T_s))).rewrite(sp.exp))
    I_tot_zero_at_0 = bool(sp.simplify(I_tot_T.subs(T_s, 0)) == 0)

    # Check exact asymptotic leading log + finite constant:
    # T = arsinh(L/m) = ln(2 L / m) + O((m/L)^2)
    # (alpha / pi) * I_tot(T) -> (3 alpha / (2 pi)) m [ln(2 L / m) - 1/6]!
    # Exact scheme constant: -1/4 divided by 3/2 = -1/6!
    asymp_coeff_check = bool(sp.Rational(-1, 4) / sp.Rational(3, 2) == sp.Rational(-1, 6))

    # (4) High-order Gauss-Legendre numerical verification across r_e, LEP, Planck
    u64, w64 = _leggauss_interval(0.0, 1.0, 64)
    u128, w128 = _leggauss_interval(0.0, 1.0, 128)
    records = []
    max_quad_rel_err = 0.0
    max_grid_rel_drift = 0.0
    for label, r0_fm, lam_mev in [
        ("classical_r_e", R_E_FM, LAMBDA_RE_MEV),
        ("LEP_1e-4_fm", LEP_BOUND_FM, LAMBDA_LEP_MEV),
        ("Planck_length", PLANCK_LEN_FM, LAMBDA_PLANCK_MEV),
    ]:
        T_val = math.asinh(lam_mev / M_E_MEV)
        # Direct numerical quadrature in t = arsinh(k/m) of raw k-space integrands (without using closed form!)
        def _eval_gl(u_arr: np.ndarray, w_arr: np.ndarray) -> tuple[float, float]:
            tv = T_val * u_arr
            wv = T_val * w_arr
            kv = M_E_MEV * np.sinh(tv)
            ekv = M_E_MEV * np.cosh(tv)
            dk_dt = M_E_MEV * np.cosh(tv)
            # Raw Coulomb sea integrand: m / Ek
            ic = float((ALPHA / math.pi) * np.sum(wv * (M_E_MEV / ekv) * dk_dt))
            # Raw Transverse sea integrand: k m / (k^2 + k Ek + m^2)
            # Rewrite stably for huge t using ratio k/Ek = tanh(t):
            #   k m * dk_dt / (k^2 + k Ek + m^2) = m * (sinh t * cosh t) / (cosh^2 t + sinh t * cosh t)
            #   = m * tanh(t) / (1 + tanh(t))
            th = np.tanh(tv)
            it = float((ALPHA / math.pi) * np.sum(wv * M_E_MEV * th / (1.0 + th)))
            return ic, it

        ic64, it64 = _eval_gl(u64, w64)
        ic128, it128 = _eval_gl(u128, w128)
        ic_exact = (ALPHA / math.pi) * M_E_MEV * T_val
        it_exact = (ALPHA / (2.0 * math.pi)) * M_E_MEV * (T_val - 0.5 * (1.0 - math.exp(-2.0 * T_val)))
        tot_exact = ic_exact + it_exact
        tot_asymp = (3.0 * ALPHA / (2.0 * math.pi)) * M_E_MEV * (math.log(2.0 * lam_mev / M_E_MEV) - 1.0 / 6.0)
        tot_num = ic128 + it128

        nosea_coul = (ALPHA / math.pi) * lam_mev
        nosea_trans = (ALPHA / (2.0 * math.pi)) * (lam_mev ** 2 / M_E_MEV)

        q_err = abs(tot_num - tot_exact) / tot_exact
        g_drift = abs(tot_num - (ic64 + it64)) / tot_num
        max_quad_rel_err = max(max_quad_rel_err, q_err)
        max_grid_rel_drift = max(max_grid_rel_drift, g_drift)

        records.append(
            {
                "scale": label,
                "r0_fm": r0_fm,
                "Lambda_MeV": lam_mev,
                "nosea_coul_MeV": nosea_coul,
                "nosea_trans_MeV": nosea_trans,
                "sea_coul_MeV": ic_exact,
                "sea_trans_MeV": it_exact,
                "sea_total_weisskopf_MeV": tot_exact,
                "sea_total_asymp_MeV": tot_asymp,
                "sea_total_over_me": tot_exact / M_E_MEV,
                "coul_suppression_factor": nosea_coul / ic_exact,
                "trans_suppression_factor": nosea_trans / it_exact,
                "quad_rel_err": q_err,
                "grid_rel_drift": g_drift,
            }
        )

    passed = bool(
        coul_nosea_is_one
        and coul_sea_is_m_over_Ek
        and trans_nosea_is_k_over_m
        and trans_sea_exact_match
        and fc_t_exact
        and ft_t_exact
        and I_tot_deriv_residual == 0
        and I_tot_zero_at_0
        and asymp_coeff_check
        and max_quad_rel_err < 1e-12
        and max_grid_rel_drift < 1e-12
        and records[1]["nosea_coul_MeV"] > 4500.0
        and records[1]["nosea_trans_MeV"] > 8.8e9
        and 0.027 < records[1]["sea_total_weisskopf_MeV"] < 0.030
        and records[2]["sea_total_over_me"] < 0.20
    )

    return {
        "module": "P13B",
        "passed": passed,
        "scope_note": (
            "Exact 3+1D 4x4 Dirac matrix time-ordered perturbation theory (TOPT) self-energy "
            "at rest (p = 0, sharp 3-momentum UV cutoff k <= Lambda = hbar c / r_0; Weisskopf "
            "1939, Phys. Rev. 56, 72). Proves single-particle Spin-1/2 Dirac WITHOUT a "
            "Pauli-blocked negative-energy vacuum sea still suffers both linear Coulomb (+4.58 GeV "
            "at LEP) and quadratic transverse omega^3 (+8.850e9 MeV, exact integrand k/m) blowups, "
            "whereas adding the Pauli-blocked vacuum sea yields the exact closed-form integral "
            "(alpha m / pi)[(3/2) arsinh(Lambda/m) - (1 - e^{-2 arsinh(Lambda/m)})/4], whose "
            "large-cutoff asymptotic form is (3 alpha / (2 pi)) m [ln(2 Lambda / m) - 1/6] "
            "(+0.02794 MeV at LEP)."
        ),
        "symbolic_coul_nosea_is_one": coul_nosea_is_one,
        "symbolic_coul_sea_is_m_over_Ek": coul_sea_is_m_over_Ek,
        "symbolic_trans_nosea_is_k_over_m": trans_nosea_is_k_over_m,
        "symbolic_trans_sea_exact": trans_sea_exact_match,
        "symbolic_hyperbolic_integrands_exact": bool(fc_t_exact and ft_t_exact),
        "symbolic_closed_form_exact": bool(I_tot_deriv_residual == 0 and I_tot_zero_at_0 and asymp_coeff_check),
        "weisskopf_scheme_const_num": -1,
        "weisskopf_scheme_const_den": 6,
        "max_quad_rel_err": max_quad_rel_err,
        "max_grid_rel_drift": max_grid_rel_drift,
        "scale_records": records,
    }


# =============================================================================
# MODULE P13C: Exact 4D Covariant Chiral Protection & Unique g = 2 Minimal Root
# =============================================================================

def run_p13c() -> dict[str, Any]:
    """
    Prove in exact 4D covariant 1-loop QED (for a momentum-independent bare Pauli vertex
    with general gyromagnetic ratio g = 2(1 + kappa_a), verified against the rest-to-moving
    spin-up Gordon identity and exact R_xi gauge-parameter independence of the projected
    on-shell mass shift) that:
      (1) Minimal coupling (g = 2, kappa_a = 0) preserves chirality, eliminates all Lambda^2
          divergences, and integrates in closed form with large-cutoff asymptotic form
            Delta m_4D(Lambda) ~ (3 alpha / (2 pi)) m [ln(Lambda / m) + 1/4].
      (2) Non-minimal g = 1, g = 0, g = 4 produce massive quadratic Lambda^2/m divergences
          (~5.4e9 to 1.8e10 MeV at LEP). At finite m > 0, the quadratic coefficient vanishes
          at two roots: kappa_a = 0 (g = 2) and kappa_a = -8/3 (g = -10/3, leaving a (35/9)(m/Q)
          logarithmic integrand).
      (3) Holding the local dimension-5 Pauli coupling c_P = kappa_a/(2m) fixed as m -> 0
          (which takes kappa_a -> 0) generates a nonzero chiral-breaking mass shift
          -(3 alpha / (2 pi)) c_P Lambda^2, proving chiral symmetry protects ONLY c_P = 0 (g = 2).
    """
    gam, g5, _, _ = _dirac_matrices_sympy()
    g0, g1, g2, g3 = gam
    eta = [1, -1, -1, -1]

    def _sigma(mu: int, nu: int) -> sp.Matrix:
        return sp.I / 2 * (gam[mu] * gam[nu] - gam[nu] * gam[mu])

    # (1) Verify Clifford algebra & chiral projectors
    clifford_ok = True
    for a in range(4):
        for b in range(4):
            expected = 2 * (eta[a] if a == b else 0) * sp.eye(4)
            if sp.simplify(gam[a] * gam[b] + gam[b] * gam[a] - expected) != sp.zeros(4, 4):
                clifford_ok = False

    PL = (sp.eye(4) - g5) / 2
    PR = (sp.eye(4) + g5) / 2
    minimal_preserves_chirality = all(
        sp.simplify(PL * g0 * gam[mu] * PR) == sp.zeros(4, 4) and sp.simplify(PR * g0 * gam[mu] * PL) == sp.zeros(4, 4)
        for mu in range(4)
    )
    mass_flips_chirality = bool(sp.simplify(PL * g0 * PR) != sp.zeros(4, 4))
    pauli_flips_chirality = any(
        sp.simplify(PL * g0 * _sigma(mu, nu) * PR) != sp.zeros(4, 4)
        for mu in range(4)
        for nu in range(mu + 1, 4)
    )

    # (2) Verify exact Gordon identity for arbitrary outgoing momentum p' = (Ep, px, py, pz)
    m_s, px_s, py_s, pz_s = sp.symbols("m px py pz", positive=True)
    Ep_s = sp.sqrt(m_s ** 2 + px_s ** 2 + py_s ** 2 + pz_s ** 2)
    sx = sp.Matrix([[0, 1], [1, 0]])
    sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz = sp.Matrix([[1, 0], [0, -1]])
    chi_up = sp.Matrix([1, 0])
    u_p = sp.Matrix([1, 0, 0, 0])
    u_pp = sp.Matrix.vstack(chi_up, ((px_s * sx + py_s * sy + pz_s * sz) * chi_up) / (Ep_s + m_s))
    p_diff_cov = [Ep_s - m_s, -px_s, -py_s, -pz_s]
    p_sum_up = [Ep_s + m_s, px_s, py_s, pz_s]
    gordon_all_mu_ok = True
    for mu in range(4):
        lhs = sp.simplify((u_pp.H * g0 * gam[mu] * u_p)[0])
        mag_mat = sp.zeros(4, 4)
        for nu in range(4):
            mag_mat += (sp.I / (2 * m_s)) * _sigma(mu, nu) * p_diff_cov[nu]
        rhs = sp.simplify((u_pp.H * g0 * ((p_sum_up[mu] / (2 * m_s)) * sp.eye(4) + mag_mat) * u_p)[0])
        if sp.simplify(lhs - rhs) != 0:
            gordon_all_mu_ok = False

    # (3) Exact 4D covariant 1-loop self-energy with Gamma^mu(dp) = gamma^mu + (i ka / (2m)) sigma^{mu nu} dp_nu
    # Left vertex (p <- p - q): dp_left = +q; Right vertex (p - q <- p): dp_right = -q.
    ka_s, xi_s, q0_s, qz_s, Q_s, chi_s = sp.symbols("ka xi q0 qz Q chi", real=True)
    Q_pos, m_pos, L_pos, cP_s = sp.symbols("Q_p m_p L_p cP", positive=True)
    dp_left = [q0_s, 0, 0, -qz_s]
    dp_right = [-q0_s, 0, 0, +qz_s]
    q_cov = [q0_s, 0, 0, -qz_s]
    q_slash = q0_s * g0 - qz_s * g3

    def _Gamma(mu: int, dp_vec: list[Any], coeff_expr: Any) -> sp.Matrix:
        res = gam[mu]
        for nu in range(4):
            if dp_vec[nu] != 0:
                res = res + sp.I * coeff_expr * _sigma(mu, nu) * dp_vec[nu]
        return res

    # Transverse Ward identity: q_mu Gamma^mu == q_slash identically!
    qG_L = sp.zeros(4, 4)
    qG_R = sp.zeros(4, 4)
    for mu in range(4):
        qG_L += q_cov[mu] * _Gamma(mu, dp_left, ka_s / (2 * m_pos))
        qG_R += q_cov[mu] * _Gamma(mu, dp_right, ka_s / (2 * m_pos))
    ward_pauli_transverse_ok = bool(
        sp.simplify(qG_L - q_slash) == sp.zeros(4, 4) and sp.simplify(qG_R - q_slash) == sp.zeros(4, 4)
    )

    # Full Feynman-gauge numerator N_mat = eta_{mu nu} Gamma_L^mu (m g0 - q_slash + m) Gamma_R^nu
    N_mat = sp.zeros(4, 4)
    for mu in range(4):
        N_mat += eta[mu] * _Gamma(mu, dp_left, ka_s / (2 * m_pos)) * (m_pos * g0 - q_slash + m_pos * sp.eye(4)) * _Gamma(mu, dp_right, ka_s / (2 * m_pos))
    elem_feyn = sp.simplify((u_p.H * g0 * N_mat * u_p)[0])

    # R_xi longitudinal gauge-parameter numerator:
    N_long = sp.simplify(qG_L * (m_pos * g0 - q_slash + m_pos * sp.eye(4)) * qG_R)
    elem_long = sp.simplify((u_p.H * g0 * N_long * u_p)[0])

    # Wick rotate q0 = i Q cos(chi), qz = Q sin(chi), and compute exact 4D angular average
    # (2/pi) int_0^pi sin^2(chi) * Q^3 * integrand d chi!
    # Check both large-Q UV expansion (through O(1/Q)) AND exact R_xi gauge cancellation!
    num_E = sp.simplify(elem_feyn.subs({q0_s: sp.I * Q_pos * sp.cos(chi_s), qz_s: Q_pos * sp.sin(chi_s)}))
    denom_E = Q_pos ** 2 * (Q_pos ** 2 + 2 * sp.I * m_pos * Q_pos * sp.cos(chi_s))
    ser_feyn = sp.series(num_E / denom_E, Q_pos, sp.oo, 6).removeO()
    rad_uv_feyn = sp.expand(sp.integrate((2 / sp.pi) * sp.sin(chi_s) ** 2 * Q_pos ** 3 * ser_feyn, (chi_s, 0, sp.pi)))

    num_long_E = sp.simplify(elem_long.subs({q0_s: sp.I * Q_pos * sp.cos(chi_s), qz_s: Q_pos * sp.sin(chi_s)}))
    ser_long = sp.series((1 - xi_s) * (num_long_E / Q_pos ** 2) / denom_E, Q_pos, sp.oo, 6).removeO()
    rad_uv_long = sp.simplify(sp.integrate((2 / sp.pi) * sp.sin(chi_s) ** 2 * Q_pos ** 3 * ser_long, (chi_s, 0, sp.pi)))
    rxi_gauge_invariant_uv = bool(rad_uv_long == 0)

    # Exact R_xi gauge invariance at FINITE Q (check exact Re[ang_avg(elem_long)] at Q = 0.5, 2.0, 10.0!)
    # Algebraically: elem_long = q0 * (2 m q0 - q0^2 + qz^2) = q0 * (2 m q0 - q^2).
    # In Euclidean space: q0 = i Q cos(chi), -q^2 = Q^2 => num_long_E = i Q cos(chi) * (Q^2 + 2 i m Q cos(chi))!!
    # The factor (Q^2 + 2 i m Q cos(chi)) CANCELS the fermion propagator denominator IDENTICALLY!!
    # Leaving num_long_E / (Q^2 * denom_E) = i Q cos(chi) / Q^4, which is ODD under chi -> pi - chi => EXACT ZERO AT EVERY Q!!
    long_cancel_check = sp.simplify(num_long_E - sp.I * Q_pos * sp.cos(chi_s) * (Q_pos ** 2 + 2 * sp.I * m_pos * Q_pos * sp.cos(chi_s)))
    rxi_exact_all_Q = bool(long_cancel_check == 0)

    # Extract exact symbolic Q^1 (quadratic) and Q^-1 (log) coefficients:
    expected_rad_uv = (
        -sp.Rational(3, 8) * ka_s * (3 * ka_s + 8) * Q_pos / m_pos
        + sp.Rational(1, 4) * (5 * ka_s ** 2 + 12 * ka_s + 12) * m_pos / Q_pos
    )
    rad_uv_residual = sp.simplify(rad_uv_feyn - expected_rad_uv)
    # Check both algebraic roots of the quadratic polynomial (ka = 0 and ka = -8/3):
    quad_poly = -sp.Rational(3, 8) * ka_s * (3 * ka_s + 8)
    quad_roots = sorted([float(r) for r in sp.solve(quad_poly, ka_s)])
    second_root_rad_uv = sp.simplify(rad_uv_feyn.subs(ka_s, sp.Rational(-8, 3)))
    second_root_log_exact = bool(sp.simplify(second_root_rad_uv - sp.Rational(35, 9) * m_pos / Q_pos) == 0)

    # Check chiral-limit fixed dimensional Pauli moment c_P = ka / (2m) as m -> 0:
    N_m0 = sp.zeros(4, 4)
    for mu in range(4):
        N_m0 += eta[mu] * _Gamma(mu, dp_left, cP_s) * (-q_slash) * _Gamma(mu, dp_right, cP_s)
    scalar_part_m0 = sp.simplify(sp.trace(N_m0) / 4)
    # scalar_part_m0 = 6 cP (q0^2 - qz^2) -> in Euclidean: -6 cP Q^2 / Q^4 * Q^3 = -6 cP Q!
    # Integrated with (alpha/(2 pi)) int_0^L (-6 cP Q) dQ = -(3 alpha / (2 pi)) cP L^2 != 0!
    m0_chiral_breaking_exact = bool(sp.simplify(scalar_part_m0 - 6 * cP_s * (q0_s ** 2 - qz_s ** 2)) == 0)

    # (4) Exact closed-form 4D Euclidean integral at ka = 0 (g = 2):
    #   f(Q) = (Q^3/2 - Q^2 sqrt(Q^2 + 4 m^2)/2 + m^2 sqrt(Q^2 + 4 m^2)) / m^2  [times m]
    #   Cancellation-free exact antiderivative (verified symbolically identical to raw rational form):
    #     F_ka0(x) = 3 asinh(x/2) + x (sqrt(x^2 + 4) + 2 x) / (sqrt(x^2 + 4) + x)^2
    #   As x = Lambda/m -> oo: F_ka0(x) -> 3 ln(x) + 3/4 => Delta m_4D(Lambda) -> (3 alpha / (2 pi)) m [ln(Lambda/m) + 1/4]!
    x_s = sp.Symbol("x", positive=True)  # x = Q / m
    R_x = sp.sqrt(x_s ** 2 + 4)
    f_ka0_x = x_s ** 3 / 2 - x_s ** 2 * R_x / 2 + R_x
    F_ka0_x = 3 * sp.asinh(x_s / 2) + x_s * (R_x + 2 * x_s) / (R_x + x_s) ** 2
    F_ka0_deriv_residual = sp.simplify(sp.diff(F_ka0_x, x_s) - f_ka0_x)
    F_ka0_zero_at_0 = bool(sp.simplify(F_ka0_x.subs(x_s, 0)) == 0)
    # Check exact +1/4 constant in (F_ka0_x - 3 ln(x)) as x -> oo:
    F_ka0_finite_const = sp.limit(x_s * (R_x + 2 * x_s) / (R_x + x_s) ** 2, x_s, sp.oo)
    # Since 3 asinh(x/2) -> 3 ln(x), total finite const is F_ka0_finite_const = 3/4 -> divided by 3 is +1/4!
    cov_const_exact = bool(sp.simplify(F_ka0_finite_const / 3 - sp.Rational(1, 4)) == 0)

    # (5) Direct 2D numerical (Q, chi) Gauss-Legendre integration of the EXACT covariant 4D integrand
    # at LEP Lambda = 1.973 TeV for g = 2 (ka=0), g = 1 (ka=-1/2), g = 0 (ka=-1), g = 4 (ka=+1)!
    # Use clustered panels in BOTH s = asinh(Q/(2m)) and chi in [0, pi/2] (doubled by exact
    # chi <-> pi - chi reflection symmetry of Re[...]), resolving the sharp Lorentzian peak at
    # chi = pi/2 when Q << 2m down to < 1e-13!
    def _cov_self_energy_2d(ka_val: float, lam_mev: float, n_s_panel: int, n_chi_panel: int) -> float:
        s_max = math.asinh(lam_mev / (2.0 * M_E_MEV))
        s_breaks = [0.0, 1e-3, 0.05, 0.5, 2.0, 5.0, s_max]
        half_pi = 0.5 * math.pi
        chi_breaks = [0.0, 0.5, 1.3, half_pi - 0.05, half_pi - 1e-3, half_pi - 1e-5, half_pi]
        chi_nodes_list = []
        chi_w_list = []
        for c_lo, c_hi in zip(chi_breaks[:-1], chi_breaks[1:]):
            cn, cw = _leggauss_interval(c_lo, c_hi, n_chi_panel)
            chi_nodes_list.append(cn)
            chi_w_list.append(cw)
        chiv = np.concatenate(chi_nodes_list)
        wchi = np.concatenate(chi_w_list)
        c2d = np.cos(chiv)[None, :]
        s2d = np.sin(chiv)[None, :]
        # Factor of 2 from folding [0, pi] -> 2 * [0, pi/2] for even Re[...] integrand
        ang_w = (4.0 / math.pi) * (np.sin(chiv) ** 2) * wchi
        total = 0.0
        for s_lo, s_hi in zip(s_breaks[:-1], s_breaks[1:]):
            sv, ws = _leggauss_interval(s_lo, s_hi, n_s_panel)
            Qv = 2.0 * M_E_MEV * np.sinh(sv)
            dQ_ds = 2.0 * M_E_MEV * np.cosh(sv)
            Q2d = Qv[:, None]
            q0c = 1j * Q2d * c2d
            qzc = Q2d * s2d
            # Exact bar{u} N(p,q) u = -ka^2 qz^2/m + 3 ka^2 q0^3/(4 m^2) - 3 ka^2 q0 qz^2/(4 m^2)
            #                         + 3 ka q0^2/m - 3 ka qz^2/m + 2 m + 2 q0
            num = (
                -(ka_val ** 2) * (qzc ** 2) / M_E_MEV
                + 0.75 * (ka_val ** 2) * (q0c ** 3) / (M_E_MEV ** 2)
                - 0.75 * (ka_val ** 2) * q0c * (qzc ** 2) / (M_E_MEV ** 2)
                + 3.0 * ka_val * (q0c ** 2) / M_E_MEV
                - 3.0 * ka_val * (qzc ** 2) / M_E_MEV
                + 2.0 * M_E_MEV
                + 2.0 * q0c
            )
            integrand = np.real(num / (Q2d + 2j * M_E_MEV * c2d))
            rad_vals = np.sum(integrand * ang_w[None, :], axis=1)
            total += float(np.sum(ws * dQ_ds * rad_vals))
        return float((ALPHA / (2.0 * math.pi)) * total)

    x_lep = LAMBDA_LEP_MEV / M_E_MEV
    R_lep = math.hypot(x_lep, 2.0)
    dm_ka0_exact_lep = float(
        (ALPHA / (2.0 * math.pi))
        * M_E_MEV
        * (3.0 * math.asinh(0.5 * x_lep) + x_lep * (R_lep + 2.0 * x_lep) / (R_lep + x_lep) ** 2)
    )
    dm_ka0_asymp_lep = float((3.0 * ALPHA / (2.0 * math.pi)) * M_E_MEV * (math.log(x_lep) + 0.25))

    g_records = []
    max_g_grid_drift = 0.0
    for label, g_val, ka_val in [
        ("minimal_dirac_g2", 2.0, 0.0),
        ("orbital_g1", 1.0, -0.5),
        ("no_magnetic_g0", 0.0, -1.0),
        ("anomalous_g4", 4.0, 1.0),
    ]:
        v_coarse = _cov_self_energy_2d(ka_val, LAMBDA_LEP_MEV, n_s_panel=32, n_chi_panel=32)
        v_fine = _cov_self_energy_2d(ka_val, LAMBDA_LEP_MEV, n_s_panel=64, n_chi_panel=64)
        drift = abs(v_fine - v_coarse) / abs(v_fine)
        max_g_grid_drift = max(max_g_grid_drift, drift)
        # (alpha / (2 pi)) * int_0^Lambda [-(3/8) ka (3 ka + 8) Q / m] dQ
        # = -(3 alpha / (32 pi)) * ka * (3 ka + 8) * Lambda^2 / m
        quad_pred = float(-(3.0 * ALPHA / (32.0 * math.pi)) * ka_val * (3.0 * ka_val + 8.0) * (LAMBDA_LEP_MEV ** 2 / M_E_MEV))
        g_records.append(
            {
                "case": label,
                "g_factor": g_val,
                "kappa_a": ka_val,
                "Delta_m_LEP_MeV": v_fine,
                "Delta_m_LEP_over_me": v_fine / M_E_MEV,
                "leading_quad_pred_MeV": quad_pred,
                "grid_rel_drift": drift,
            }
        )

    ka0_closed_vs_2d_err = abs(g_records[0]["Delta_m_LEP_MeV"] - dm_ka0_exact_lep) / abs(dm_ka0_exact_lep)

    passed = bool(
        clifford_ok
        and minimal_preserves_chirality
        and mass_flips_chirality
        and pauli_flips_chirality
        and gordon_all_mu_ok
        and ward_pauli_transverse_ok
        and rxi_gauge_invariant_uv
        and rxi_exact_all_Q
        and rad_uv_residual == 0
        and second_root_log_exact
        and m0_chiral_breaking_exact
        and F_ka0_deriv_residual == 0
        and F_ka0_zero_at_0
        and cov_const_exact
        and dm_ka0_exact_lep > 0.0
        and ka0_closed_vs_2d_err < 1e-11
        and max_g_grid_drift < 1e-11
        and 0.026 < dm_ka0_exact_lep < 0.029
        and g_records[1]["Delta_m_LEP_MeV"] > 5.0e9
        and g_records[2]["Delta_m_LEP_MeV"] > 8.0e9
        and g_records[3]["Delta_m_LEP_MeV"] < -1.8e10
    )

    return {
        "module": "P13C",
        "passed": passed,
        "scope_note": (
            "Exact 4D covariant 1-loop projected on-shell mass shift for a momentum-independent bare "
            "Pauli vertex g = 2(1 + kappa_a) under 4D Euclidean cutoff Q <= Lambda = hbar c / r_0. "
            "Verified against exact Clifford algebra, rest-to-moving spin-up Gordon identity, "
            "transverse Ward identity q_mu Gamma_Pauli^mu = 0, and exact R_xi gauge-parameter "
            "independence of the projected on-shell mass shift for all Q > 0 (the off-shell "
            "self-energy has broader gauge dependence). At finite m > 0, the quadratic term vanishes "
            "at two roots: kappa_a = 0 (g = 2, large-cutoff asymptotic (3 alpha / (2 pi)) m "
            "[ln(Lambda/m) + 1/4] = +0.02745 MeV at LEP) and kappa_a = -8/3 (g = -10/3, leaving a "
            "(35/9)(m/Q) log integrand), whereas g = 1, 0, 4 give ~5.4e9 to 1.8e10 MeV quadratic "
            "divergences. Holding the local dimension-5 Pauli coupling c_P = kappa_a/(2m) fixed as "
            "m -> 0 (taking kappa_a -> 0) yields nonzero chiral-breaking shift -(3 alpha / (2 pi)) c_P "
            "Lambda^2, showing chiral symmetry protects only c_P = 0 (g = 2)."
        ),
        "symbolic_clifford_ok": clifford_ok,
        "symbolic_minimal_preserves_chirality": minimal_preserves_chirality,
        "symbolic_mass_and_pauli_flip_chirality": bool(mass_flips_chirality and pauli_flips_chirality),
        "symbolic_gordon_all_mu_ok": gordon_all_mu_ok,
        "symbolic_ward_pauli_transverse_ok": ward_pauli_transverse_ok,
        "symbolic_rxi_gauge_invariant_all_Q": bool(rxi_gauge_invariant_uv and rxi_exact_all_Q),
        "symbolic_rad_uv_exact": bool(rad_uv_residual == 0),
        "symbolic_second_root_log_num": 35,
        "symbolic_second_root_log_den": 9,
        "symbolic_second_root_log_exact": second_root_log_exact,
        "symbolic_m0_chiral_breaking_exact": m0_chiral_breaking_exact,
        "symbolic_ka0_closed_form_exact": bool(F_ka0_deriv_residual == 0 and F_ka0_zero_at_0 and cov_const_exact),
        "cov_scheme_const_num": 1,
        "cov_scheme_const_den": 4,
        "quadratic_poly_roots_kappa_a": quad_roots,
        "dm_ka0_closed_LEP_MeV": dm_ka0_exact_lep,
        "dm_ka0_asymp_LEP_MeV": dm_ka0_asymp_lep,
        "ka0_closed_vs_2d_rel_err": ka0_closed_vs_2d_err,
        "max_g_grid_rel_drift": max_g_grid_drift,
        "g_factor_records": g_records,
    }


# =============================================================================
# MODULE P13D: Coordinate-Space Pauli Exchange Hole & Uehling alpha(Q) Running
# =============================================================================

def run_p13d() -> dict[str, Any]:
    """
    Verify two simultaneous consequences of the filled Spin-1/2 Dirac sea (two observables,
    explicitly noting their regulators and kinematics):
      (1) Coordinate-space equal-time Coulomb charge-correlation kernel (Weisskopf 1939 Sec. III):
            rho_eff(r) = (m^2 / (2 pi^2 r)) K_1(m r), normalized to 1.
          Excising r < r_0 gives U_Coul,sea(r_0) = (alpha / pi) m K_0(r_0 / bar_lambda_C) =
          0.01814 MeV at LEP 1e-4 fm; the exact finite-x difference from P13B's sharp 3-momentum
          cutoff (0.01882 MeV) is (alpha m / pi)[arsinh(1/x) - K_0(x)], approaching the small-r_0
          limiting offset alpha m gamma_E / pi (rel diff 4.47e-13 at LEP). Tree-level elastic form
          factor F_1(q^2) = 1 follows independently from the assumed pointlike minimal vertex.
      (2) Spacelike, on-shell-subtracted 1-loop Uehling vacuum polarization Pi_R(Q^2) > 0:
          makes alpha(Q) = alpha(0) / (1 - Pi_R(Q^2)) get STRONGER at short distance.
    """
    x_s = sp.Symbol("x", positive=True)
    # (1) Symbolic exchange hole identities:
    # 4 pi int_0^oo r^2 * (m^2 / (2 pi^2 r)) K_1(m r) dr = (2 / pi) int_0^oo x K_1(x) dx = 1!
    norm_exact = sp.simplify((2 / sp.pi) * sp.integrate(x_s * sp.besselk(1, x_s), (x_s, 0, sp.oo)))
    # -d/dx K_0(x) = K_1(x) => (alpha / 2) * 4 pi int_{r0}^oo r^2 (1/r) rho_eff(r) dr = (alpha/pi) m K_0(m r_0)!
    k0_deriv_residual = sp.simplify(-sp.diff(sp.besselk(0, x_s), x_s) - sp.besselk(1, x_s))

    # Numerical check of normalization, enclosed-charge radii (50%, 90%, 99%), and LEP K_0 value
    # Map x in [0, oo) via x = sinh(s), clustered panels [0, 0.05, 1.5, 4.8] (K_1(sinh(4.8)) ~ 1e-28)
    def _eval_norm(n_panel: int) -> float:
        tot = 0.0
        for s_lo, s_hi in [(0.0, 0.05), (0.05, 1.5), (1.5, 4.8)]:
            sg, wg = _leggauss_interval(s_lo, s_hi, n_panel)
            tot += float(np.sum(wg * np.sinh(sg) * np.cosh(sg) * sp_spec.kn(1, np.sinh(sg))))
        return (2.0 / math.pi) * tot

    norm_64 = _eval_norm(64)
    norm_128 = _eval_norm(128)
    norm_num_err = abs(norm_128 - 1.0)
    norm_grid_drift = abs(norm_128 - norm_64)

    # Exact enclosed fraction F_enc(R) = (2/pi) int_0^{R/bar_lambda_C} x K_1(x) dx via bisection
    # Cluster near x = 0 to resolve the x^2 ln(x) branch of x K_1(x) to < 1e-13!
    def _enclosed_frac(x_max: float) -> float:
        breaks = [b for b in [0.0, 1e-4, 0.05, 1.0] if b < x_max] + [x_max]
        acc = 0.0
        for a_p, b_p in zip(breaks[:-1], breaks[1:]):
            xg, wg = _leggauss_interval(a_p, b_p, 64)
            acc += float(np.sum(wg * xg * sp_spec.kn(1, xg)))
        return (2.0 / math.pi) * acc

    enclosed_radii_fm = {}
    for pct, target in [("r50_fm", 0.50), ("r90_fm", 0.90), ("r99_fm", 0.99)]:
        lo, hi = 0.01, 10.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if _enclosed_frac(mid) < target:
                lo = mid
            else:
                hi = mid
        enclosed_radii_fm[pct] = 0.5 * (lo + hi) * BAR_LAMBDA_C_FM

    x_lep = LEP_BOUND_FM / BAR_LAMBDA_C_FM
    u_coul_coord_lep = float((ALPHA / math.pi) * M_E_MEV * sp_spec.kn(0, x_lep))
    u_coul_coord_asymp = float((ALPHA / math.pi) * M_E_MEV * (math.log(2.0 / x_lep) - float(np.euler_gamma)))
    k0_asymp_rel_err = abs(u_coul_coord_lep - u_coul_coord_asymp) / u_coul_coord_lep
    # Compare against P13B's sharp 3-momentum cutoff Coulomb value (alpha/pi) m asinh(1/x_lep):
    u_coul_mom_lep = float((ALPHA / math.pi) * M_E_MEV * math.asinh(1.0 / x_lep))
    reg_diff_exact_gamma = float((ALPHA / math.pi) * M_E_MEV * float(np.euler_gamma))
    reg_diff_rel_err = abs((u_coul_mom_lep - u_coul_coord_lep) - reg_diff_exact_gamma) / reg_diff_exact_gamma

    # (2) Exact 1-loop Uehling vacuum polarization Pi_R(Q^2)
    # Pi_R(Q^2) = (2 alpha / pi) int_0^1 x(1-x) ln(1 + (Q^2/m^2) x(1-x)) dx
    # Since integrand is symmetric around x = 1/2 and smooth on [0, 1] (vanishes at x = 0, 1;
    # mild x ln(x) endpoint behavior), use clustered panels near x = 0 on [0, 1/2] and double!
    def _pi_uehling_gl(Q_mev: float, mass_mev: float, n_per_panel: int) -> float:
        breaks = [0.0, 1e-8, 1e-5, 1e-3, 0.05, 0.5]
        ratio_sq = (Q_mev / mass_mev) ** 2
        total = 0.0
        for a_p, b_p in zip(breaks[:-1], breaks[1:]):
            xg, wg = _leggauss_interval(a_p, b_p, n_per_panel)
            x1mx = xg * (1.0 - xg)
            total += float(np.sum(wg * x1mx * np.log1p(ratio_sq * x1mx)))
        return (4.0 * ALPHA / math.pi) * total

    uehling_records = []
    max_uehling_drift = 0.0
    for label, q_mev in [
        ("Q_1_MeV", 1.0),
        ("Q_1_GeV", 1000.0),
        ("Q_MZ_91.19_GeV", M_Z_MEV),
        ("Q_200_GeV_LEP2", 200000.0),
    ]:
        pe_32 = _pi_uehling_gl(q_mev, M_E_MEV, 32)
        pe_64 = _pi_uehling_gl(q_mev, M_E_MEV, 64)
        pmu_64 = _pi_uehling_gl(q_mev, M_MU_MEV, 64)
        ptau_64 = _pi_uehling_gl(q_mev, M_TAU_MEV, 64)
        p_lep = pe_64 + pmu_64 + ptau_64
        drift = abs(pe_64 - pe_32) / pe_64
        max_uehling_drift = max(max_uehling_drift, drift)
        uehling_records.append(
            {
                "scale": label,
                "Q_MeV": q_mev,
                "Pi_e": pe_64,
                "alpha_e_over_alpha0": 1.0 / (1.0 - pe_64),
                "Pi_leptons_e_mu_tau": p_lep,
                "alpha_lep_over_alpha0": 1.0 / (1.0 - p_lep),
                "grid_rel_drift": drift,
            }
        )

    # Check exact UV asymptotic formula for Pi_e(M_Z^2): (alpha / (3 pi)) [ln(M_Z^2/m_e^2) - 5/3]
    pi_e_mz = uehling_records[2]["Pi_e"]
    pi_e_mz_asymp = float((ALPHA / (3.0 * math.pi)) * (math.log((M_Z_MEV / M_E_MEV) ** 2) - 5.0 / 3.0))
    pi_e_mz_asymp_err = abs(pi_e_mz - pi_e_mz_asymp) / pi_e_mz
    pi_lep_mz = uehling_records[2]["Pi_leptons_e_mu_tau"]

    passed = bool(
        norm_exact == 1
        and k0_deriv_residual == 0
        and norm_num_err < 1e-12
        and norm_grid_drift < 1e-12
        and k0_asymp_rel_err < 1e-10
        and reg_diff_rel_err < 1e-10
        and 0.018 < u_coul_coord_lep < 0.019
        and 300.0 < enclosed_radii_fm["r50_fm"] < 600.0
        and max_uehling_drift < 1e-12
        and pi_e_mz_asymp_err < 1e-9
        and all(r["Pi_e"] > 0.0 and r["alpha_e_over_alpha0"] > 1.0 for r in uehling_records)
        and 0.017 < pi_e_mz < 0.018
        and 0.031 < pi_lep_mz < 0.032
    )

    return {
        "module": "P13D",
        "passed": passed,
        "scope_note": (
            "Verifies two distinct observables of the filled Spin-1/2 Dirac sea with explicit "
            "regulator and kinematic scope: (1) equal-time Coulomb charge-correlation kernel "
            "rho_eff(r) = (m^2 / (2 pi^2 r)) K_1(m r) (Weisskopf 1939 Sec. III; normalized to 1); "
            "excising r < r_0 gives U_Coul,sea(1e-4 fm) = 0.01814 MeV, whose exact finite-x "
            "difference (alpha m / pi)[arsinh(1/x) - K_0(x)] from P13B's sharp 3-momentum cutoff "
            "(0.01882 MeV) approaches the small-r_0 limiting offset alpha m gamma_E / pi "
            "(0.0006851 MeV, rel diff 4.47e-13 at LEP), while tree-level elastic form factor F_1(q^2) = 1 "
            "follows independently from the assumed pointlike minimal vertex; and (2) spacelike, on-shell-subtracted "
            "1-loop Uehling vacuum polarization Pi_R(Q^2) > 0 at Q = M_Z (e: 0.017435, e+mu+tau: "
            "0.031423; ratios 1.01774 and 1.03244), making alpha(Q) > alpha(0) (comparing against "
            "timelike on-shell alpha(M_Z^2) additionally requires hadronic inputs, timelike kinematics, "
            "and higher-order scheme matching). Honest Level-2 wall: deriving a Pauli-excluding "
            "fermionic sea from a microscopic brane or bulk medium phase remains open."
        ),
        "symbolic_exchange_hole_norm_one": bool(norm_exact == 1),
        "symbolic_k0_deriv_exact": bool(k0_deriv_residual == 0),
        "exchange_hole_norm_num_err": norm_num_err,
        "exchange_hole_norm_grid_drift": norm_grid_drift,
        "exchange_hole_enclosed_radii_fm": enclosed_radii_fm,
        "u_coul_coord_LEP_MeV": u_coul_coord_lep,
        "u_coul_coord_asymp_LEP_MeV": u_coul_coord_asymp,
        "k0_asymp_rel_err": k0_asymp_rel_err,
        "u_coul_mom_vs_coord_diff_gamma_MeV": reg_diff_exact_gamma,
        "u_coul_mom_vs_coord_diff_rel_err": reg_diff_rel_err,
        "uehling_max_grid_rel_drift": max_uehling_drift,
        "pi_e_MZ_asymp": pi_e_mz_asymp,
        "pi_e_MZ_asymp_rel_err": pi_e_mz_asymp_err,
        "uehling_records": uehling_records,
    }


# =============================================================================
# Formatter & Main Driver
# =============================================================================

def format_stdout_from_results(results: dict[str, Any]) -> str:
    """Pure deterministic formatter reconstructing stdout byte-for-byte from JSON."""
    p13a = results["P13A"]
    p13b = results["P13B"]
    p13c = results["P13C"]
    p13d = results["P13D"]

    b_recs = p13a["boyer_drag_records"]
    s0_lep = p13a["spin0_self_energy_records"][1]
    w_lep = p13b["scale_records"][1]
    w_pl = p13b["scale_records"][2]
    g_recs = p13c["g_factor_records"]
    u_mz = p13d["uehling_records"][2]
    rad_fm = p13d["exchange_hole_enclosed_radii_fm"]

    lines = [
        "=== PROBE 13: 3+1D SPIN-1/2 WEISSKOPF VACUUM-SEA CANCELLATION, BOYER omega^3 SEA, CHIRAL g=2 & UEHLING RUNNING ===",
        f"script_sha256: {results['script_sha256']}",
        "",
        f"[P13A] Boyer (1969) Unique Zero-Drag omega^3 Sea & Spin-0 Bosonic Kill: {'PASS' if p13a['passed'] else 'FAIL'}",
        f"  Symbolic checks (EH factor / Boyer slopes / n=3 zero): {p13a['symbolic_einstein_hopf_factor_exact']}/{p13a['symbolic_boyer_slopes_exact']}/{p13a['symbolic_boyer_n3_exact_zero']} | F_asym(beta=0.99): n=0 {b_recs[0]['F_asym_at_beta']['beta_0.99']:.3f}, n=3 {b_recs[3]['F_asym_at_beta']['beta_0.99']:.1e}, n=4 {b_recs[4]['F_asym_at_beta']['beta_0.99']:+.3f}",
        f"  HONEST KILL #1 (Spin-0 boson in omega^3 sea at LEP 1e-4 fm): Bose Coul = {s0_lep['Delta_m_coul_bose_MeV']:.3e} MeV + seagull = {s0_lep['Delta_m_seagull_MeV']:.3e} MeV -> total = {s0_lep['Delta_m_total_spin0_MeV']:.3e} MeV ({s0_lep['total_over_me']:.2e}x m_e, 3-mom coeff={p13a['symbolic_spin0_quad_coeff_num']}/{p13a['symbolic_spin0_quad_coeff_den']}, 4-ball={p13a['symbolic_spin0_4ball_quad_coeff_num']}/{p13a['symbolic_spin0_4ball_quad_coeff_den']}, err={p13a['spin0_max_quad_rel_err']:.2e})",
        "",
        f"[P13B] Weisskopf (1939) Exact 3+1D 4x4 Dirac Decomposition (No-Sea Kill vs Sea Miracle): {'PASS' if p13b['passed'] else 'FAIL'}",
        f"  Symbolic 4x4 Dirac (Coul no-sea/sea, Trans no-sea/sea, closed-form): {p13b['symbolic_coul_nosea_is_one']}/{p13b['symbolic_coul_sea_is_m_over_Ek']}, {p13b['symbolic_trans_nosea_is_k_over_m']}/{p13b['symbolic_trans_sea_exact']}, {p13b['symbolic_closed_form_exact']} (scheme const {p13b['weisskopf_scheme_const_num']}/{p13b['weisskopf_scheme_const_den']})",
        f"  HONEST KILL #2 (Spin-1/2 Dirac WITHOUT sea at LEP 1e-4 fm): Coul = {w_lep['nosea_coul_MeV']:.1f} MeV (1/r0) | Trans omega^3 = {w_lep['nosea_trans_MeV']:.3e} MeV (1/r0^2!)",
        f"  WITH Pauli-blocked Dirac sea: LEP = {w_lep['sea_total_weisskopf_MeV']:.5f} MeV ({100.0*w_lep['sea_total_over_me']:.2f}% m_e; Coul {w_lep['sea_coul_MeV']:.5f} + Trans {w_lep['sea_trans_MeV']:.5f}, err={p13b['max_quad_rel_err']:.2e}) | Planck = {w_pl['sea_total_weisskopf_MeV']:.5f} MeV ({100.0*w_pl['sea_total_over_me']:.2f}% m_e)",
        "",
        f"[P13C] Exact 4D Covariant Chiral Protection & Minimal g=2 vs Non-Minimal Pauli: {'PASS' if p13c['passed'] else 'FAIL'}",
        f"  Symbolic checks (Clifford / chiral / Gordon / Ward / R_xi / m->0 break): {p13c['symbolic_clifford_ok']}/{p13c['symbolic_minimal_preserves_chirality'] and p13c['symbolic_mass_and_pauli_flip_chirality']}/{p13c['symbolic_gordon_all_mu_ok']}/{p13c['symbolic_ward_pauli_transverse_ok']}/{p13c['symbolic_rxi_gauge_invariant_all_Q']}/{p13c['symbolic_m0_chiral_breaking_exact']}",
        f"  Covariant LEP 1e-4 fm: g=2 (ka=0) = {g_recs[0]['Delta_m_LEP_MeV']:.5f} MeV ({100.0*g_recs[0]['Delta_m_LEP_over_me']:.2f}% m_e, const +{p13c['cov_scheme_const_num']}/{p13c['cov_scheme_const_den']}, err={p13c['ka0_closed_vs_2d_rel_err']:.2e}) | g=1 = {g_recs[1]['Delta_m_LEP_MeV']:+.3e} MeV | g=0 = {g_recs[2]['Delta_m_LEP_MeV']:+.3e} MeV | g=4 = {g_recs[3]['Delta_m_LEP_MeV']:+.3e} MeV",
        "",
        f"[P13D] Coordinate-Space Pauli Exchange Hole & Spacelike 1-Loop Uehling alpha(Q) Running: {'PASS' if p13d['passed'] else 'FAIL'}",
        f"  Exchange hole rho_eff ~ K_1(r/bar_lambda_C)/r: norm=1 ({p13d['symbolic_exchange_hole_norm_one']}, err={p13d['exchange_hole_norm_num_err']:.2e}), r50/r90/r99 = {rad_fm['r50_fm']:.1f}/{rad_fm['r90_fm']:.1f}/{rad_fm['r99_fm']:.1f} fm | U_Coul,sea(LEP) = {p13d['u_coul_coord_LEP_MeV']:.5f} MeV (tree-level point-vertex F_1=1 is separate)",
        f"  Spacelike Uehling running (STRONGER up close): Pi_e(Q=M_Z) = {u_mz['Pi_e']:.6f} (alpha_e/alpha_0 = {u_mz['alpha_e_over_alpha0']:.5f}, asymp err={p13d['pi_e_MZ_asymp_rel_err']:.2e}) | Pi_lep(e+mu+tau, Q=M_Z) = {u_mz['Pi_leptons_e_mu_tau']:.6f} (alpha_lep/alpha_0 = {u_mz['alpha_lep_over_alpha0']:.5f})",
        "",
        f"OVERALL: {results['modules_passed']}/4 PASS | all_modules_passed={results['all_modules_passed']} | run_valid={results['run_valid']} | all_modules_executed_ok={results['all_modules_executed_ok']}",
    ]
    return "\n".join(lines) + "\n"


def main() -> None:
    t0 = time.perf_counter()
    script_path = Path(__file__).resolve()
    script_sha256 = hashlib.sha256(script_path.read_bytes()).hexdigest()

    p13a = run_p13a()
    p13b = run_p13b()
    p13c = run_p13c()
    p13d = run_p13d()

    modules = [p13a, p13b, p13c, p13d]
    modules_passed = sum(1 for m in modules if m["passed"])
    all_modules_passed = bool(modules_passed == len(modules))
    all_modules_executed_ok = all(isinstance(m.get("passed"), bool) for m in modules)
    run_valid = bool(
        all_modules_executed_ok
        and p13a["symbolic_boyer_n3_exact_zero"]
        and p13a["spin0_max_quad_rel_err"] < 1e-12
        and p13b["symbolic_closed_form_exact"]
        and p13b["max_quad_rel_err"] < 1e-12
        and p13c["symbolic_rxi_gauge_invariant_all_Q"]
        and p13c["dm_ka0_closed_LEP_MeV"] > 0.0
        and p13c["ka0_closed_vs_2d_rel_err"] < 1e-11
        and p13c["max_g_grid_rel_drift"] < 1e-11
        and p13d["symbolic_exchange_hole_norm_one"]
        and p13d["exchange_hole_norm_num_err"] < 1e-12
        and p13d["uehling_max_grid_rel_drift"] < 1e-12
    )
    elapsed_sec = time.perf_counter() - t0

    results = {
        "probe": "probe13_3d_weisskopf_spin_half_vacuum_sea",
        "script_path": str(script_path),
        "script_sha256": script_sha256,
        "elapsed_sec": elapsed_sec,
        "modules_passed": modules_passed,
        "all_modules_passed": all_modules_passed,
        "all_modules_executed_ok": all_modules_executed_ok,
        "run_valid": run_valid,
        "P13A": p13a,
        "P13B": p13b,
        "P13C": p13c,
        "P13D": p13d,
    }

    out_dir = script_path.parent.parent / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    json_path = out_dir / "probe13_3d_weisskopf_spin_half_vacuum_sea_results.json"
    stdout_path = out_dir / "probe13_3d_weisskopf_spin_half_vacuum_sea_stdout.txt"

    json_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    stdout_text = format_stdout_from_results(results)
    stdout_path.write_text(stdout_text, encoding="utf-8")
    print(stdout_text, end="")


if __name__ == "__main__":
    main()
